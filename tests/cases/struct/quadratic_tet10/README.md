# **Problem Description**

Inflation of a thick-walled cylinder discretized with quadratic tetrahedra
(TET10), solved with the displacement-based solid equation.

The case covers two places where the solver evaluates shape functions inside
curved elements:

- The follower pressure load on `endo`. `eq_assem::b_neu_folw_p` evaluates the
  shape functions of the parent element at the Gauss points of each face
  element. It used to locate those points by inverse-mapping their physical
  coordinates with Newton's method, whose tolerance is relative to the
  coordinates. On this mesh the iteration stops just outside the curved face
  at 24 of the 168 Gauss points of `endo`, and the shape function bounds check
  that followed aborted the run before the first iteration. The points are now
  computed from the reference coordinates of the face nodes, which is exact.
- The stress post-processing. `post::tensor_post` computes the stress-type
  outputs at the corner nodes and interpolates them to the mid-edge nodes, so
  the case enables every stress-type output. 84 of the 864 mid-edge nodes of
  this mesh lie outside the straight-sided tetrahedron spanned by their four
  corner nodes, by up to 10% of a shape function.

A linear mesh, or a quadratic mesh with straight edges, leaves both untested.

## Geometry and model

A 90 degree sector of the wall of a cylinder, `Ri` = 10 mm, `Re` = 12 mm,
`L` = 4 mm, with 2 elements through the wall (144 elements, 325 nodes). The
geometry is translated by 0.1 m along each axis, so the axis of the cylinder
is the line x = y = 0.1 m. Like an image-based mesh, it lies far from the
origin compared to the size of its elements.

- `base`, `top`: `u_z` = 0 (fixed length, free to slide in the plane)
- `y0`, `x0`: symmetry planes, `u_y` = 0 and `u_x` = 0
- `endo`: follower pressure load of 2 kPa

The material is neo-Hookean with `mu` = 100 kPa and a Simo-Taylor 91
dilational penalty with `kappa` = 2 `mu`. The penalty is soft on purpose: the
mesh is coarse, and a nearly incompressible penalty makes the
displacement-based element lock, which is not what this case covers.

## Mesh

The mesh is structured: each cell of a (radius, angle, axis) grid is split into
6 tetrahedra. The nodes on `endo` and `epi`, corner and mid-edge, lie on the
exact cylinders, so these faces are curved to second order. The other mid-edge
nodes lie at the midpoints of their straight edges, where a mesh generator that
curves only the boundary of a mesh places them, which distorts the elements
next to the curved faces. `generate_mesh.py` writes the mesh.
