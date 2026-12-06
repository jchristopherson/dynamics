"""Builds a Gmsh mesh of a silicon MEMS resonator for mems_modal_example.f90.

The device is a planar, two-stage resonator lying in the z = 0 plane.  A
square shuttle (proof mass) hangs inside a rectangular frame from a pair of
clamped-clamped beams on each side, and the frame hangs from four folded
flexures that terminate at anchors.  The shuttle and frame are meshed with
quadrilateral shell elements; the flexures and their connecting tabs and
trusses are meshed with two-node line elements for 3D beam elements.

Geometry is defined and written in micrometers, consistent with the uMKS
unit system (um, kg, s, uN, MPa) used by the Fortran example.  Each region is
placed in a physical group whose tag must match the tags in
mems_modal_example.f90.

Usage:
    python mesh_builder.py [--output mems_device.msh] [--gui]
"""
import argparse
import math
import os

import gmsh

# Geometry, in micrometers.  The device is symmetric about the x and y axes.
SHUTTLE_HALF = 150.0      # half-width of the square shuttle
INNER_FLEXURE_X = 185.0   # x-location of the shuttle suspension beams
CAVITY_HALF_X = 215.0     # half-width of the frame cavity
CAVITY_HALF_Y = 200.0     # half-height of the cavity and shuttle suspension beams
FRAME_HALF_X = 275.0      # half-width of the frame
FRAME_HALF_Y = 260.0      # half-height of the frame
INNER_LEG_X = 305.0       # x-location of the folded-flexure legs on the frame side
OUTER_LEG_X = 325.0       # x-location of the folded-flexure legs on the anchor side
LEG_LENGTH = 280.0        # length of each folded-flexure leg

# Target element sizes, in micrometers.
PLATE_SIZE = 25.0
BEAM_SIZE = 20.0

# Physical group tags.  These must match mems_modal_example.f90.
FLEXURE = 1
CONNECTOR = 2
SHUTTLE = 3
FRAME = 4
ANCHOR = 5


class GeometryBuilder:
    """Creates Gmsh points and lines once so that regions share nodes."""

    def __init__(self):
        self.points = {}
        self.coordinates = {}
        self.lines = {}

    def point(self, x, y):
        """Gets the tag of the point at (x, y), creating it if needed."""
        key = (round(x, 6), round(y, 6))
        if key not in self.points:
            tag = gmsh.model.geo.addPoint(x, y, 0.0)
            self.points[key] = tag
            self.coordinates[tag] = (x, y)
        return self.points[key]

    def line(self, p, q, size):
        """Gets a signed line tag from point p to point q, creating it if
        needed.  New lines are divided into segments no longer than size."""
        if (p, q) in self.lines:
            return self.lines[(p, q)]
        if (q, p) in self.lines:
            return -self.lines[(q, p)]
        tag = gmsh.model.geo.addLine(p, q)
        (x1, y1), (x2, y2) = self.coordinates[p], self.coordinates[q]
        segments = max(1, math.ceil(math.hypot(x2 - x1, y2 - y1) / size - 1.0e-9))
        gmsh.model.geo.mesh.setTransfiniteCurve(tag, segments + 1)
        self.lines[(p, q)] = tag
        return tag

    def polyline(self, xy):
        """Creates beam lines through a sequence of (x, y) locations."""
        pts = [self.point(x, y) for x, y in xy]
        return [abs(self.line(p, q, BEAM_SIZE)) for p, q in zip(pts[:-1], pts[1:])]

    def plate(self, xs, ys, keep=lambda x, y: True):
        """Creates structured quadrilateral patches on the grid defined by the
        breakpoints xs and ys.  A patch is created only if keep returns True
        at its center."""
        surfaces = []
        for x0, x1 in zip(xs[:-1], xs[1:]):
            for y0, y1 in zip(ys[:-1], ys[1:]):
                if not keep(0.5 * (x0 + x1), 0.5 * (y0 + y1)):
                    continue
                corners = [self.point(x0, y0), self.point(x1, y0),
                           self.point(x1, y1), self.point(x0, y1)]
                edges = [self.line(corners[i], corners[(i + 1) % 4], PLATE_SIZE)
                         for i in range(4)]
                loop = gmsh.model.geo.addCurveLoop(edges)
                surface = gmsh.model.geo.addPlaneSurface([loop])
                gmsh.model.geo.mesh.setTransfiniteSurface(surface)
                gmsh.model.geo.mesh.setRecombine(2, surface)
                surfaces.append(surface)
        return surfaces


def build_geometry():
    """Builds the device geometry and assigns the physical groups."""
    geo = GeometryBuilder()

    shuttle = geo.plate([-SHUTTLE_HALF, SHUTTLE_HALF],
                        [-SHUTTLE_HALF, 0.0, SHUTTLE_HALF])

    # Breakpoints place nodes where the beams attach to the frame.
    frame = geo.plate(
        [-FRAME_HALF_X, -CAVITY_HALF_X, -INNER_FLEXURE_X,
         INNER_FLEXURE_X, CAVITY_HALF_X, FRAME_HALF_X],
        [-FRAME_HALF_Y, -CAVITY_HALF_Y, 0.0, CAVITY_HALF_Y, FRAME_HALF_Y],
        keep=lambda x, y: abs(x) > CAVITY_HALF_X or abs(y) > CAVITY_HALF_Y)

    flexures = []
    connectors = []
    anchors = []
    for s in (-1.0, 1.0):
        # Shuttle suspension: a tab to the midpoint of a clamped-clamped beam
        connectors += geo.polyline([(s * SHUTTLE_HALF, 0.0), (s * INNER_FLEXURE_X, 0.0)])
        flexures += geo.polyline([(s * INNER_FLEXURE_X, -CAVITY_HALF_Y),
                                  (s * INNER_FLEXURE_X, 0.0),
                                  (s * INNER_FLEXURE_X, CAVITY_HALF_Y)])

        # Frame suspension: a tab to an upper and a lower folded flexure
        connectors += geo.polyline([(s * FRAME_HALF_X, 0.0), (s * INNER_LEG_X, 0.0)])
        for t in (-1.0, 1.0):
            flexures += geo.polyline([(s * INNER_LEG_X, 0.0), (s * INNER_LEG_X, t * LEG_LENGTH)])
            connectors += geo.polyline([(s * INNER_LEG_X, t * LEG_LENGTH),
                                        (s * OUTER_LEG_X, t * LEG_LENGTH)])
            flexures += geo.polyline([(s * OUTER_LEG_X, t * LEG_LENGTH), (s * OUTER_LEG_X, 0.0)])
        anchors.append(geo.point(s * OUTER_LEG_X, 0.0))

    gmsh.model.geo.synchronize()
    gmsh.model.addPhysicalGroup(1, flexures, FLEXURE, name="flexure")
    gmsh.model.addPhysicalGroup(1, connectors, CONNECTOR, name="connector")
    gmsh.model.addPhysicalGroup(2, shuttle, SHUTTLE, name="shuttle")
    gmsh.model.addPhysicalGroup(2, frame, FRAME, name="frame")
    gmsh.model.addPhysicalGroup(0, anchors, ANCHOR, name="anchor")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "mems_device.msh"),
        help="the mesh file to write")
    parser.add_argument("--gui", action="store_true", help="show the mesh in the Gmsh GUI")
    args = parser.parse_args()

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.model.add("mems_device")
        build_geometry()
        gmsh.model.mesh.generate(2)

        # The reader in dynamics supports ASCII MSH 4.1.  Coordinates remain in
        # micrometers to match the uMKS units used by the Fortran example.
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.write(args.output)

        if args.gui:
            gmsh.fltk.run()
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()