"""Generate the mesh of the quadratic_tet10 case.

A 90 degree sector of the wall of a cylinder, discretized with quadratic
tetrahedra. Each cell of a (radius, angle, axis) grid is split into 6
tetrahedra that share the diagonal of the cell. The nodes on the lumen (endo)
and outer (epi) surfaces lie on the exact cylinders, so these faces are curved
to second order. The other mid-edge nodes lie at the midpoints of their
straight edges, where a mesh generator that curves only the boundary of a mesh
places them. The mesh is translated by OFFSET along each axis.

Writes mesh/mesh-complete.mesh.vtu and mesh/mesh-surfaces/*.vtu next to this
script.
"""

import itertools
import os

import numpy as np

R_INNER = 0.010
R_OUTER = 0.012
LENGTH = 0.004
ANGLE = np.pi / 2
N_RADIAL = 2
N_ANGULAR = 6
N_AXIAL = 2
OFFSET = 0.1

# VTK node order of the edges of a quadratic tetrahedron and triangle
TET_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
TRI_EDGES = [(0, 1), (1, 2), (2, 0)]
VTK_QUADRATIC_TETRA = 24
VTK_QUADRATIC_TRIANGLE = 22


def grid_points():
    """Nodes on a grid with half the cell size, indexed by (i, j, k) along
    radius, angle and axis. Corners have even indices, mid-edge nodes at
    least one odd index."""
    ni, nj, nk = 2 * N_RADIAL + 1, 2 * N_ANGULAR + 1, 2 * N_AXIAL + 1
    r = np.linspace(R_INNER, R_OUTER, ni)
    theta = np.linspace(0.0, ANGLE, nj)
    z = np.linspace(0.0, LENGTH, nk)

    points = np.zeros((ni, nj, nk, 3))
    for i, j, k in itertools.product(range(ni), range(nj), range(nk)):
        points[i, j, k] = (r[i] * np.cos(theta[j]), r[i] * np.sin(theta[j]), z[k])

    # Mid-edge nodes off the curved surfaces sit at the midpoints of their
    # straight edges. Each node is the midpoint of the edge from
    # (i, j, k) - d to (i, j, k) + d, where d is 1 for the odd indices.
    for i, j, k in itertools.product(range(1, ni - 1), range(nj), range(nk)):
        d = np.array([i % 2, j % 2, k % 2])
        if d.any():
            a = tuple(np.array([i, j, k]) - d)
            b = tuple(np.array([i, j, k]) + d)
            points[i, j, k] = 0.5 * (points[a] + points[b])

    return points


def tetrahedra(points):
    """Split each cell into the 6 tetrahedra along the paths from its corner
    (0, 0, 0) to its corner (1, 1, 1), in positive VTK orientation."""
    tets = []
    for i, j, k in itertools.product(range(N_RADIAL), range(N_ANGULAR), range(N_AXIAL)):
        for axes in itertools.permutations(range(3)):
            step = [0, 0, 0]
            corners = [(2 * i, 2 * j, 2 * k)]
            for axis in axes:
                step[axis] += 2
                corners.append((2 * i + step[0], 2 * j + step[1], 2 * k + step[2]))

            x = [points[c] for c in corners]
            if np.dot(np.cross(x[1] - x[0], x[2] - x[0]), x[3] - x[0]) < 0.0:
                corners[1], corners[2] = corners[2], corners[1]

            mids = [tuple((np.array(corners[a]) + np.array(corners[b])) // 2) for a, b in TET_EDGES]
            tets.append(corners + mids)
    return tets


def boundary_faces(points, tets):
    """Faces of the tetrahedra that only one tetrahedron has, grouped by the
    surface they lie on, with their nodes ordered so that the normal points
    out of the mesh."""
    ni, nj, nk = points.shape[:3]
    owners = {}
    for e, tet in enumerate(tets):
        for face in itertools.combinations(range(4), 3):
            key = frozenset(tet[a] for a in face)
            owners.setdefault(key, []).append((e, face))

    groups = {name: [] for name in ("base", "endo", "epi", "top", "y0", "x0")}
    for key, owner in owners.items():
        if len(owner) > 1:
            continue
        e, face = owner[0]
        tet = tets[e]
        corners = [tet[a] for a in face]
        index = np.array(corners)

        if np.all(index[:, 0] == 0):
            name = "endo"
        elif np.all(index[:, 0] == ni - 1):
            name = "epi"
        elif np.all(index[:, 2] == 0):
            name = "base"
        elif np.all(index[:, 2] == nk - 1):
            name = "top"
        elif np.all(index[:, 1] == 0):
            name = "y0"
        elif np.all(index[:, 1] == nj - 1):
            name = "x0"
        else:
            raise RuntimeError("boundary face on no surface")

        opposite = [tet[a] for a in range(4) if a not in face][0]
        x = [points[c] for c in corners]
        if np.dot(np.cross(x[1] - x[0], x[2] - x[0]), x[0] - points[opposite]) < 0.0:
            corners[1], corners[2] = corners[2], corners[1]

        edge_nodes = {frozenset((tet[a], tet[b])): tet[4 + m] for m, (a, b) in enumerate(TET_EDGES)}
        mids = [edge_nodes[frozenset((corners[a], corners[b]))] for a, b in TRI_EDGES]
        groups[name].append((e, corners + mids))
    return groups


def write_vtu(path, points, cells, vtk_type, node_ids, element_ids, region_name, region_ids):
    """Write an ASCII VTU file with the coordinates at full double precision."""
    def data_array(name, data_type, values, components=None):
        attribute = f' NumberOfComponents="{components}"' if components else ""
        return ([f'<DataArray type="{data_type}" Name="{name}"{attribute} format="ascii">']
                + list(values) + ["</DataArray>"])

    lines = ['<?xml version="1.0"?>',
             '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">',
             "<UnstructuredGrid>",
             f'<Piece NumberOfPoints="{len(points)}" NumberOfCells="{len(cells)}">',
             "<PointData>"]
    lines += data_array("GlobalNodeID", "Int32", map(str, node_ids))
    lines += ["</PointData>", "<CellData>"]
    lines += data_array("GlobalElementID", "Int32", map(str, element_ids))
    lines += data_array(region_name, "Int32", map(str, region_ids))
    lines += ["</CellData>", "<Points>"]
    lines += data_array("Points", "Float64", (" ".join(f"{c:.17g}" for c in p) for p in points), 3)
    lines += ["</Points>", "<Cells>"]
    lines += data_array("connectivity", "Int64", (str(n) for cell in cells for n in cell))
    lines += data_array("offsets", "Int64", (str(len(cells[0]) * (c + 1)) for c in range(len(cells))))
    lines += data_array("types", "UInt8", [str(vtk_type)] * len(cells))
    lines += ["</Cells>", "</Piece>", "</UnstructuredGrid>", "</VTKFile>"]

    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    folder = os.path.join(os.path.dirname(os.path.realpath(__file__)), "mesh")
    os.makedirs(os.path.join(folder, "mesh-surfaces"), exist_ok=True)

    points = grid_points()
    tets = tetrahedra(points)
    faces = boundary_faces(points, tets)

    # Number the nodes in grid order, with k slowest and i fastest
    ni, nj, nk = points.shape[:3]
    def node(index):
        i, j, k = index
        return (k * nj + j) * ni + i
    coordinates = points.transpose(2, 1, 0, 3).reshape(-1, 3) + OFFSET

    cells = [[node(c) for c in tet] for tet in tets]
    write_vtu(os.path.join(folder, "mesh-complete.mesh.vtu"), coordinates, cells, VTK_QUADRATIC_TETRA,
              range(1, len(coordinates) + 1), range(1, len(cells) + 1), "ModelRegionID", [1] * len(cells))

    face_ids = {"base": 1, "endo": 2, "epi": 3, "top": 4, "y0": 5, "x0": 6}
    for name, elements in faces.items():
        nodes = sorted({node(c) for _, conn in elements for c in conn})
        local = {n: a for a, n in enumerate(nodes)}
        face_cells = [[local[node(c)] for c in conn] for _, conn in elements]
        write_vtu(os.path.join(folder, "mesh-surfaces", name + ".vtu"), coordinates[nodes], face_cells,
                  VTK_QUADRATIC_TRIANGLE, [n + 1 for n in nodes], [e + 1 for e, _ in elements],
                  "ModelFaceID", [face_ids[name]] * len(elements))

    print(f"{len(coordinates)} nodes, {len(cells)} elements")


if __name__ == "__main__":
    main()
