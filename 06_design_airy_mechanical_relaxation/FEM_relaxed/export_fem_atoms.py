"""Collect Abaqus job output and write a CPS8R-interpolated atom snapshot."""

import argparse
import json
from pathlib import Path

from abaqusConstants import DOUBLE_PRECISION, NODAL
from odbAccess import openOdb


def collect_job_output(project, fem_dir):
    job = "airy_fem"
    root_odb = project / (job + ".odb")
    status = project / (job + ".sta")
    odb = fem_dir / root_odb.name
    if (project / (job + ".lck")).exists():
        raise RuntimeError("The root Abaqus ODB is locked. Wait for Abaqus to finish.")
    # Retain the source status until the ODB has moved, so collection can be retried.
    suffixes = (".dat", ".msg", ".log", ".com", ".prt",
                ".sim", ".mdl", ".stt", ".res", ".fil", ".odb", ".sta")
    outputs = [project / (job + suffix) for suffix in suffixes
               if (project / (job + suffix)).is_file()]
    if not root_odb.is_file():
        if not odb.is_file() or any(path != status for path in outputs):
            raise FileNotFoundError("No completed Abaqus ODB at {}.".format(root_odb))
        if not outputs:
            return odb
    if not status.is_file() or "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" not in status.read_text(errors="replace"):
        raise RuntimeError("Check the root Abaqus status file before collecting the job: {}".format(status))
    if (fem_dir / (job + ".lck")).exists():
        raise RuntimeError("The destination Abaqus ODB is locked: {}".format(odb))
    fem_dir.mkdir(parents=True, exist_ok=True)
    for path in outputs:
        path.replace(fem_dir / path.name)
    return odb


def read_atoms(path):
    atoms = []
    with path.open() as source:
        for line in source:
            if line.split("#", 1)[0].strip() == "Atoms":
                break
        for line in source:
            fields = line.split("#", 1)[0].split()
            if not fields:
                continue
            if not fields[0].isdigit():
                break
            label, kind, x, y, z = fields
            atoms.append((int(label), int(kind), float(x), float(y), float(z)))
    atoms.sort()
    if not atoms or any(row[0] != k for k, row in enumerate(atoms, 1)):
        raise ValueError("Expected consecutive atom IDs in the reference data file.")
    return atoms


def read_mesh(odb_path):
    odb = openOdb(str(odb_path.resolve()), readOnly=True)
    try:
        frame = odb.steps["LOAD"].frames[-1]
        status = str(odb.diagnosticData.jobStatus)
        if status != "JOB_STATUS_COMPLETED_SUCCESSFULLY" or abs(frame.frameValue - 1) > 1e-9:
            raise RuntimeError("Abaqus did not complete the final load increment.")
        values = frame.fieldOutputs["U"].getSubset(position=NODAL).values
        if not values or any(value.precision != DOUBLE_PRECISION for value in values):
            raise RuntimeError("Submit Abaqus with output_precision=full.")
        instance = values[0].instance
        if any(value.instance.name != instance.name for value in values):
            raise ValueError("Expected a single FEM instance.")
        xy = {node.label: node.coordinates[:2] for node in instance.nodes}
        displacement = {value.nodeLabel: value.dataDouble[:2] for value in values}
        if displacement.keys() != xy.keys():
            raise ValueError("The ODB lacks nodal displacements.")
        elements = []
        for element in instance.elements:
            if element.type != "CPS8R":
                raise ValueError("Expected CPS8R elements.")
            elements.append(tuple(element.connectivity))
        return xy, elements, displacement
    finally:
        odb.close()


def read_input_mesh(path):
    nodes = {}
    elements = []
    section = None
    with path.open() as source:
        for line in source:
            line = line.strip()
            if not line or line.startswith("**"):
                continue
            if line.startswith("*"):
                section = line.split(",", 1)[0].upper()
            elif section == "*NODE":
                label, x, y = line.split(",")
                nodes[int(label)] = (float(x), float(y))
            elif section == "*ELEMENT":
                elements.append(tuple(map(int, line.split(",")[1:])))
    if not nodes or not elements or any(len(row) != 8 for row in elements):
        raise ValueError("Expected the rectangular CPS8R input generated for project 06.")
    return nodes, elements


def shape8(xi, eta):
    weights = [
        0.25 * (1 + s * xi) * (1 + t * eta) * (s * xi + t * eta - 1)
        for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))
    ]
    weights.extend(
        (0.5 * (1 - xi**2) * (1 - eta), 0.5 * (1 + xi) * (1 - eta**2),
         0.5 * (1 - xi**2) * (1 + eta), 0.5 * (1 - xi) * (1 - eta**2))
    )
    return weights


def interpolate(atoms, xy, elements, displacements):
    xlo, ylo = (min(point[k] for point in xy.values()) for k in range(2))
    xhi, yhi = (max(point[k] for point in xy.values()) for k in range(2))
    nx = len({xy[conn[0]][0] for conn in elements})
    ny = len({xy[conn[0]][1] for conn in elements})
    hx, hy = (xhi - xlo) / nx, (yhi - ylo) / ny
    grid = {}
    for conn in elements:
        x, y = xy[conn[0]]
        i, j = round((x - xlo) / hx), round((y - ylo) / hy)
        if abs(x - xlo - i * hx) > 1e-5 or abs(y - ylo - j * hy) > 1e-5:
            raise ValueError("Expected a uniform rectangular CPS8R mesh.")
        grid[i, j] = [displacements[node] for node in conn]
    if len(grid) != nx * ny:
        raise ValueError("The CPS8R mesh does not fill the rectangle.")
    result = []
    for label, kind, x, y, z in atoms:
        xn, yn = x / 10, y / 10
        # Abaqus stores reference mesh coordinates with finite precision.
        if not (xlo - 1e-5 <= xn <= xhi + 1e-5 and ylo - 1e-5 <= yn <= yhi + 1e-5):
            raise ValueError("Reference atom {} lies outside the FEM domain.".format(label))
        rx = min(max((xn - xlo) / hx, 0), nx)
        ry = min(max((yn - ylo) / hy, 0), ny)
        i, j = min(int(rx), nx - 1), min(int(ry), ny - 1)
        weights = shape8(2 * (rx - i) - 1, 2 * (ry - j) - 1)
        u = grid[i, j]
        dx, dy = (10 * sum(w * a[k] for w, a in zip(weights, u)) for k in range(2))
        result.append((label, kind, x + dx, y + dy, z))
    return result


def write_dump(path, atoms):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    with temp.open("w", newline="\n") as out:
        out.write("ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{}\n".format(len(atoms)))
        out.write("ITEM: BOX BOUNDS ff ff ff\n")
        for k in range(2, 5):
            xyz = [row[k] for row in atoms]
            out.write("{:.17g} {:.17g}\n".format(min(xyz) - 20, max(xyz) + 20))
        out.write("ITEM: ATOMS id type x y z\n")
        for row in atoms:
            out.write("{} {} {:.17g} {:.17g} {:.17g}\n".format(*row))
    temp.replace(path)


if __name__ == "__main__":
    project = Path(__file__).resolve().parent.parent
    case_id = json.loads((project / "case.json").read_text(encoding="utf-8"))["case_id"]
    result = project / "result" / case_id
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--odb", type=Path, help="Read this ODB directly instead of collecting root job files.")
    parser.add_argument("--input", type=Path, default=project / "FEM_relaxed" / "airy_fem.inp")
    parser.add_argument("--reference", type=Path, default=result / "structure" / (case_id + "_undeformed.dat"))
    parser.add_argument("--output", type=Path, default=result / "fem" / (case_id + "_fem_relaxed.lammpstrj"))
    args = parser.parse_args()
    odb_path = args.odb if args.odb is not None else collect_job_output(project, result / "fem")
    odb_nodes, odb_elements, displacement = read_mesh(odb_path)
    # Use the input coordinates to avoid rounding the material-point interpolation.
    nodes, elements = read_input_mesh(args.input)
    if (nodes.keys() != odb_nodes.keys() or set(elements) != set(odb_elements)
            or any(abs(x - y) > 1e-5 for key in nodes for x, y in zip(nodes[key], odb_nodes[key]))):
        raise ValueError("The Abaqus input mesh does not match the ODB.")
    atoms = interpolate(read_atoms(args.reference), nodes, elements, displacement)
    write_dump(args.output, atoms)
    print("Wrote {} atoms to {}".format(len(atoms), args.output))
