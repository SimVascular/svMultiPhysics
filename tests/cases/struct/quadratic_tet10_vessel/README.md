# **Problem Description**

The setup of `quadratic_tet10` on the TET10 vessel mesh of `fluid/quadratic_tet10`,
which this case reads from that folder. The solid fills the vessel mesh, is fixed
at the inflow and both outlet faces, and carries a follower pressure load of
2 kPa on the wall. Material, solver settings and time stepping are those of
`quadratic_tet10`, apart from the linear solver tolerance (see below).

The mid-edge nodes on the wall lie off the straight edges, on the curved vessel
surface (by a median of 7% and up to 23% of the edge length). The mesh also lies
far from the origin: its centroid is about 40 mean edge lengths away from it.
The case covers two computations on the curved wall faces.

- `eq_assem::b_neu_folw_p` evaluates the shape functions of the parent element
  at the Gauss points of each wall face element. It used to find those points
  by inverting the map of the parent element with Newton's method, whose
  stopping tolerance is relative to the coordinates. On this mesh the inversion
  failed at 12 of the 1981 Gauss points of the wall (at 11 the shape functions
  at its result fell outside their bounds, at 1 it did not converge), and the
  solver aborted during the first assembly with "Error in computing shape
  functions". The points are now computed from the reference coordinates of
  the face nodes, which is exact.
- `nn::gnnb` orients the normal of a face element by comparing it with the
  vector from a node of the parent element off the face to a node on the face.
  On a curved face the normal turns, and at 46 of the 1981 Gauss points of the
  wall it pointed into the element. That reversed the pressure load there and
  changed the displacement by up to 46% of its largest value. The normal is now
  oriented by the normal of the flat triangle through the face corners.

The linear solver keeps its default absolute tolerance. With the absolute
tolerance of 1e-20 used in `quadratic_tet10`, the last Newton iteration of a
time step solves a system whose right-hand side is at round-off level, and BICG
diverges there on 4 ranks.
