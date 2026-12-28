#!/usr/bin/env python3
"""
Batch mesh exporter for "Plumbing the 7-Vertex Torus" (Matthew Gifford).

Reads certified coordinates and triangulations directly from either:
  - the Zenodo/archive zip (plumbing_7vertex_torus_v1.1.zip), or
  - an extracted plumbing_7vertex_torus_v1.1/ directory.

Exports for every certified Section 9 surface (plus the unsqueezed 2-torus comparison):
  - meshes/solid/<id>_80mm.stl         Watertight binary STL (outward normals, resting on z=0)
  - meshes/wireframe/<id>_wireframe_80mm.stl 3D-printable 1-skeleton wireframe (struts + node spheres)
  - meshes/obj/<id>.obj                Exact certified coordinates with per-torus OBJ groups
  - meshes/json/<id>.json              Structured combinatorics, coordinates, ports & links
  - meshes/catalog.json                Master index of all exported meshes
"""

import argparse
import glob
import io
import json
import math
import os
import struct
import zipfile
from collections import Counter, deque
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# Archive reader (works seamlessly with either a .zip file or a directory)
# ---------------------------------------------------------------------------
class ArchiveReader:
    def __init__(self, source_path: str):
        self.source_path = source_path
        self.is_zip = zipfile.is_zipfile(source_path)
        self.zf = zipfile.ZipFile(source_path, "r") if self.is_zip else None
        if self.is_zip:
            names = self.zf.namelist()
            # Detect optional top-level prefix such as "plumbing_7vertex_torus_v1.1/"
            self.prefix = ""
            for n in names:
                if n.endswith("code/engine.py"):
                    self.prefix = n[: -len("code/engine.py")]
                    break
        else:
            root = Path(source_path)
            if (root / "code" / "engine.py").exists():
                self.root = root
            elif (root / "plumbing_7vertex_torus_v1.1" / "code" / "engine.py").exists():
                self.root = root / "plumbing_7vertex_torus_v1.1"
            else:
                raise FileNotFoundError(f"Could not locate code/engine.py under {source_path}")

    def read_bytes(self, rel_path: str) -> bytes:
        if self.is_zip:
            return self.zf.read(self.prefix + rel_path)
        return (self.root / rel_path).read_bytes()

    def read_text(self, rel_path: str) -> str:
        return self.read_bytes(rel_path).decode("utf-8")

    def load_npy(self, rel_path: str) -> np.ndarray:
        return np.load(io.BytesIO(self.read_bytes(rel_path)))

    def close(self):
        if self.zf is not None:
            self.zf.close()


# ---------------------------------------------------------------------------
# Topology & orientation verification
# ---------------------------------------------------------------------------
def orient_faces_outward(coords, faces):
    """Coherently orient a closed orientable triangulated surface with positive signed volume."""
    n_f = len(faces)
    edge_to_faces = {}
    for fi, f in enumerate(faces):
        for k in range(3):
            u, v = f[k], f[(k + 1) % 3]
            e = (min(u, v), max(u, v))
            edge_to_faces.setdefault(e, []).append((fi, u, v))
    for e, lst in edge_to_faces.items():
        if len(lst) != 2:
            raise ValueError(f"Non-manifold edge {e} incident to {len(lst)} faces")

    oriented = [None] * n_f
    oriented[0] = tuple(faces[0])
    q = deque([0])
    while q:
        fi = q.popleft()
        f = oriented[fi]
        for k in range(3):
            u, v = f[k], f[(k + 1) % 3]
            e = (min(u, v), max(u, v))
            for fj, _, _ in edge_to_faces[e]:
                if fj == fi or oriented[fj] is not None:
                    continue
                g = tuple(faces[fj])
                g_edges = [(g[0], g[1]), (g[1], g[2]), (g[2], g[0])]
                if (v, u) in g_edges:
                    oriented[fj] = g
                elif (u, v) in g_edges:
                    oriented[fj] = (g[0], g[2], g[1])
                else:
                    raise ValueError(f"Shared edge {e} missing in neighbor face {g}")
                q.append(fj)

    if any(x is None for x in oriented):
        raise ValueError("Disconnected surface mesh")

    de = Counter()
    for a, b, c in oriented:
        de[(a, b)] += 1
        de[(b, c)] += 1
        de[(c, a)] += 1
    if not all(cnt == 1 and de[(e[1], e[0])] == 1 for e, cnt in de.items()):
        raise ValueError("Orientation coherence check failed")

    pts = np.asarray(coords, dtype=np.float64)
    vol = 0.0
    for a, b, c in oriented:
        vol += float(np.dot(pts[a], np.cross(pts[b], pts[c]))) / 6.0
    if vol < 0:
        oriented = [(a, c, b) for (a, b, c) in oriented]
        vol = -vol
    return [list(f) for f in oriented], vol


def build_links(faces, n_verts):
    """Extract coherently ordered cyclic link for every vertex."""
    links = []
    for v in range(n_verts):
        nxt = {}
        for a, b, c in faces:
            if a == v:
                nxt[b] = c
            elif b == v:
                nxt[c] = a
            elif c == v:
                nxt[a] = b
        start = next(iter(nxt))
        cyc = [start]
        cur = nxt[start]
        while cur != start:
            cyc.append(cur)
            cur = nxt[cur]
        if len(cyc) != len(nxt):
            raise ValueError(f"Pinch point detected at vertex {v}")
        links.append(cyc)
    return links


def unique_edges(faces):
    edges = set()
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)):
            edges.add((min(u, v), max(u, v)))
    return sorted(edges)


# ---------------------------------------------------------------------------
# 3D mesh builders & binary STL / OBJ writers
# ---------------------------------------------------------------------------
def scale_to_mm(coords, target_size_mm: float):
    """Center in XY, sit flat on z = 0, and scale max bounding-box dimension to target_size_mm."""
    pts = np.asarray(coords, dtype=np.float64)
    mn = pts.min(axis=0)
    mx = pts.max(axis=0)
    span = float(np.max(mx - mn))
    scale = target_size_mm / span if span > 0 else 1.0
    cx, cy = 0.5 * (mn[0] + mx[0]), 0.5 * (mn[1] + mx[1])
    cz = mn[2]
    scaled = np.column_stack([(pts[:, 0] - cx) * scale, (pts[:, 1] - cy) * scale, (pts[:, 2] - cz) * scale])
    bbox = (scaled.max(axis=0) - scaled.min(axis=0)).tolist()
    return scaled, bbox, scale


def write_binary_stl(path: Path, triangles: np.ndarray, header_text: str):
    """Write a binary STL from an (N, 3, 3) array of triangle vertices."""
    tris = np.asarray(triangles, dtype=np.float64)
    n_tris = len(tris)
    header = header_text.encode("ascii", errors="replace")[:80].ljust(80, b" ")

    v0 = tris[:, 0, :]
    v1 = tris[:, 1, :]
    v2 = tris[:, 2, :]
    normals = np.cross(v1 - v0, v2 - v0)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    normals = np.where(norms > 1e-15, normals / np.maximum(norms, 1e-15), 0.0)

    rec_dtype = np.dtype(
        [("normal", "<f4", (3,)), ("v0", "<f4", (3,)), ("v1", "<f4", (3,)), ("v2", "<f4", (3,)), ("attr", "<u2")]
    )
    buf = np.zeros(n_tris, dtype=rec_dtype)
    buf["normal"] = normals.astype(np.float32)
    buf["v0"] = v0.astype(np.float32)
    buf["v1"] = v1.astype(np.float32)
    buf["v2"] = v2.astype(np.float32)

    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(header)
        f.write(struct.pack("<I", n_tris))
        f.write(buf.tobytes())


def write_obj(path: Path, surf: dict):
    """Write an exact-coordinate Wavefront OBJ grouped by source torus copy."""
    lines = [
        f"# {surf['name']}",
        f"# V={surf['V']} E={surf['E']} F={surf['F']} genus={surf['genus']} chi={surf['chi']}",
        f"# {surf['coordNote']}",
        f"o {surf['id']}",
    ]
    for p in surf["coords"]:
        lines.append(f"v {p[0]:.12g} {p[1]:.12g} {p[2]:.12g}")

    by_torus = {}
    for fi, (a, b, c) in enumerate(surf["faces"]):
        t = surf["faceTorus"][fi]
        by_torus.setdefault(t, []).append((a, b, c))

    for t in sorted(by_torus):
        lines.append(f"g torus_{t}")
        for a, b, c in by_torus[t]:
            lines.append(f"f {a + 1} {b + 1} {c + 1}")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def unit_icosphere(subdivisions: int = 2):
    """Generate a watertight unit icosphere with outward-facing triangles."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    verts = [
        (-1, phi, 0), (1, phi, 0), (-1, -phi, 0), (1, -phi, 0),
        (0, -1, phi), (0, 1, phi), (0, -1, -phi), (0, 1, -phi),
        (phi, 0, -1), (phi, 0, 1), (-phi, 0, -1), (-phi, 0, 1),
    ]
    verts = [tuple(np.array(v, float) / np.linalg.norm(v)) for v in verts]
    faces = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    for _ in range(subdivisions):
        mid_cache = {}
        new_faces = []

        def midpoint(i, j):
            key = (min(i, j), max(i, j))
            if key in mid_cache:
                return mid_cache[key]
            m = np.array(verts[i]) + np.array(verts[j])
            m /= np.linalg.norm(m)
            idx = len(verts)
            verts.append(tuple(m))
            mid_cache[key] = idx
            return idx

        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            new_faces.extend([(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)])
        faces = new_faces

    v_arr = np.asarray(verts, dtype=np.float64)
    tris = np.array([[v_arr[a], v_arr[b], v_arr[c]] for a, b, c in faces], dtype=np.float64)
    # Ensure outward winding
    for idx in range(len(tris)):
        t = tris[idx]
        if np.dot(np.cross(t[1] - t[0], t[2] - t[0]), t.mean(axis=0)) < 0:
            tris[idx] = t[[0, 2, 1]]
    return tris


def capped_cylinder_triangles(p0: np.ndarray, p1: np.ndarray, radius: float, segments: int = 16):
    """Build a closed, outward-oriented cylinder from p0 to p1."""
    axis = p1 - p0
    length = float(np.linalg.norm(axis))
    if length < 1e-9:
        return np.empty((0, 3, 3), dtype=np.float64)
    w = axis / length
    ref = np.array([1.0, 0.0, 0.0]) if abs(w[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    u = np.cross(w, ref)
    u /= np.linalg.norm(u)
    v = np.cross(w, u)

    angles = np.linspace(0.0, 2.0 * math.pi, segments, endpoint=False)
    ring0 = np.array([p0 + radius * (math.cos(a) * u + math.sin(a) * v) for a in angles])
    ring1 = np.array([p1 + radius * (math.cos(a) * u + math.sin(a) * v) for a in angles])

    tris = []
    for i in range(segments):
        j = (i + 1) % segments
        # Side quad (outward normal points along cos*u + sin*v)
        tris.append([ring0[i], ring0[j], ring1[j]])
        tris.append([ring0[i], ring1[j], ring1[i]])
        # End caps
        tris.append([p0, ring0[j], ring0[i]])
        tris.append([p1, ring1[i], ring1[j]])
    return np.asarray(tris, dtype=np.float64)


def build_wireframe_triangles(coords_mm: np.ndarray, edges, strut_r: float, node_r: float, sphere_subdiv: int = 2, cyl_seg: int = 16):
    """Assemble a 3D-printable 1-skeleton wireframe mesh (spheres at vertices + capped struts along edges)."""
    base_sphere = unit_icosphere(sphere_subdiv)
    chunks = []
    for p in coords_mm:
        chunks.append(base_sphere * node_r + p[None, None, :])
    for u, v in edges:
        chunks.append(capped_cylinder_triangles(coords_mm[u], coords_mm[v], strut_r, cyl_seg))
    tris = np.concatenate(chunks, axis=0)
    # Shift up slightly so the bottom of the lowest node sphere sits flush on z = 0
    z_min = float(tris[:, :, 2].min())
    tris[:, :, 2] -= z_min
    return tris


# ---------------------------------------------------------------------------
# Surface extraction from the verified archive
# ---------------------------------------------------------------------------
def load_all_surfaces(reader: ArchiveReader):
    OF = [
        [0, 1, 3], [1, 2, 4], [2, 3, 5], [3, 4, 6], [4, 5, 0], [5, 6, 1], [6, 0, 2],
        [0, 3, 2], [1, 4, 3], [2, 5, 4], [3, 6, 5], [4, 0, 6], [5, 1, 0], [6, 2, 1],
    ]

    # 1. Lee's 7-vertex Császár torus
    lee_coords = [
        [float(x) for x in line.split()]
        for line in reader.read_text("data/lee_torus.txt").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    lee_faces, lee_vol = orient_faces_outward(lee_coords, OF)

    # 2. Two-torus mirrored plumbing (Proposition 9.1): certified tight (alpha=0.3) & unsqueezed (alpha=0.0)
    port2 = (0, 4, 6)
    new_vs = [1, 2, 3, 5]
    idx_map = {0: 0, 4: 4, 6: 6, 1: 7, 2: 8, 3: 9, 5: 10}
    dimer_raw_faces, dimer_face_torus = [], []
    for f in OF:
        if set(f) != set(port2):
            dimer_raw_faces.append(list(f))
            dimer_face_torus.append(0)
    for f in OF:
        if set(f) != set(port2):
            dimer_raw_faces.append([idx_map[f[0]], idx_map[f[2]], idx_map[f[1]]])
            dimer_face_torus.append(1)

    def dimer_coords_alpha(alpha: float):
        m = np.array([-1.0, 23.0, 12.0])
        mm = float(np.dot(m, m))
        cen = np.mean([lee_coords[v] for v in port2], axis=0)
        pts = [list(p) for p in lee_coords]
        for v in new_vs:
            pv = np.array(lee_coords[v], dtype=np.float64)
            d = float(pv[0] - 23.0 * pv[1] - 12.0 * pv[2] + 72.0)
            refl = pv + 2.0 * d * m / mm
            pts.append((cen + (1.0 / (1.0 + alpha * d)) * (refl - cen)).tolist())
        return pts

    dimer_tight_coords = dimer_coords_alpha(0.3)
    dimer_tight_faces, _ = orient_faces_outward(dimer_tight_coords, dimer_raw_faces)
    dimer_unsqueezed_coords = dimer_coords_alpha(0.0)
    dimer_unsqueezed_faces, _ = orient_faces_outward(dimer_unsqueezed_coords, dimer_raw_faces)

    # 3-5. Three-torus cycles (via code/engine.py)
    ns_eng = {}
    exec(reader.read_text("code/engine.py"), ns_eng)
    OF_eng, glue_eng = ns_eng["OF"], ns_eng["glue"]

    def build_trimer(fl):
        necks = [(0, 0, 1, 0, 0, fl[0]), (1, 9, 2, 0, 0, fl[1]), (2, 9, 0, 9, 0, fl[2])]
        vu, eu, xu, rem, partner = glue_eng(3, necks)
        lab, faces, ftorus = {}, [], []
        for t in range(3):
            for k in range(14):
                if (t, k) in rem:
                    continue
                faces.append([lab.setdefault(vu.f((t, v)), len(lab)) for v in OF_eng[k]])
                ftorus.append(t)
        ports = [[lab[vu.f((t1, v))] for v in OF_eng[f1]] for (t1, f1, t2, f2, r, s) in necks]
        return faces, ftorus, ports

    triA_raw, triA_torus, triA_ports = build_trimer((0, 1, 1))
    triB_raw, triB_torus, triB_ports = build_trimer((0, 0, 0))
    triA_int = np.rint(reader.load_npy("data/trimer_mirrored_tight_D64.npy") * 64).astype(int).tolist()
    triB_tight_int = np.rint(reader.load_npy("data/trimer_onechirality_tight_D32.npy") * 32).astype(int).tolist()
    triB_nontight_int = np.rint(reader.load_npy("data/trimer_onechirality_nontight_D32.npy") * 32).astype(int).tolist()

    triA_faces, _ = orient_faces_outward(triA_int, triA_raw)
    triB_tight_faces, _ = orient_faces_outward(triB_tight_int, triB_raw)
    triB_nontight_faces, _ = orient_faces_outward(triB_nontight_int, triB_raw)

    # 6-7. 15-vertex genus-5 Diamond surfaces (tight & non-tight)
    d_tight = json.loads(reader.read_text("data/bridge/diamond_tight_scale96.json"))
    d_nontight = json.loads(reader.read_text("data/bridge/diamond_nontight_scale32.json"))
    ns_eng2 = {}
    exec(reader.read_text("code/bridge/engine2.py"), ns_eng2)
    d_necks = d_tight["necks_t1_face1_t2_face2_rot"]
    _, _, cls_map = ns_eng2["glue"](4, d_necks)
    removed_e2 = set()
    for t1, f1, t2, f2, r in d_necks:
        removed_e2.add((t1, f1))
        removed_e2.add((t2, f2))
    diam_torus = [t for t in range(4) for f in range(14) if (t, f) not in removed_e2]
    diam_ports = [[cls_map[(t1, v)] for v in ns_eng2["ORI"][f1]] for (t1, f1, t2, f2, r) in d_necks]

    diam_tight_faces, _ = orient_faces_outward(d_tight["coords"], d_tight["faces"])
    diam_nontight_faces, _ = orient_faces_outward(d_nontight["coords"], d_nontight["faces"])

    specs = [
        dict(
            id="lee_torus",
            name="Csaszar Torus (Lee Realization)",
            V=7, E=21, F=14, genus=1, chi=0, tori=1, rho=0, tight=True,
            cellsTotal=342, scale=1, coordNote="Exact integer coordinates (signed volume 422)",
            rawCoords=[[int(c) for c in p] for p in lee_coords],
            coords=lee_coords, faces=lee_faces, faceTorus=[0] * 14, ports=[],
        ),
        dict(
            id="dimer_stacked_tight",
            name="Two-Torus Plumbing, One Mirrored (Tight, alpha=0.3)",
            V=11, E=39, F=26, genus=2, chi=-2, tori=2, rho=0, tight=True,
            cellsTotal=1336, scale=1, coordNote="Exact rational coordinates (Proposition 9.1, alpha = 3/10)",
            rawCoords=dimer_tight_coords,
            coords=dimer_tight_coords, faces=dimer_tight_faces, faceTorus=dimer_face_torus, ports=[[0, 4, 6]],
        ),
        dict(
            id="dimer_unsqueezed_nontight",
            name="Two-Torus Plumbing, One Mirrored (Unsqueezed Comparison, alpha=0)",
            V=11, E=39, F=26, genus=2, chi=-2, tori=2, rho=0, tight=False,
            cellsTotal=1326, scale=1, coordNote="Exact reflection without projective squeeze (alpha = 0; ~4-5% non-tight)",
            rawCoords=dimer_unsqueezed_coords,
            coords=dimer_unsqueezed_coords, faces=dimer_unsqueezed_faces, faceTorus=dimer_face_torus, ports=[[0, 4, 6]],
        ),
        dict(
            id="trimer_mirrored_tight",
            name="Three-Torus Cycle, One Mirrored (Tight)",
            V=12, E=54, F=36, genus=4, chi=-6, tori=3, rho=0, tight=True,
            cellsTotal=2604, scale=64, coordNote="Exact integer coordinates / 64 (2,604/2,604 cells = 10)",
            rawCoords=triA_int,
            coords=[[c / 64.0 for c in p] for p in triA_int],
            faces=triA_faces, faceTorus=triA_torus, ports=triA_ports,
        ),
        dict(
            id="trimer_onechirality_tight",
            name="Three-Torus Cycle, One Chirality (Tight)",
            V=12, E=54, F=36, genus=4, chi=-6, tori=3, rho=0, tight=True,
            cellsTotal=2604, scale=32, coordNote="Exact integer coordinates / 32 (2,604/2,604 cells = 10)",
            rawCoords=triB_tight_int,
            coords=[[c / 32.0 for c in p] for p in triB_tight_int],
            faces=triB_tight_faces, faceTorus=triB_torus, ports=triB_ports,
        ),
        dict(
            id="trimer_onechirality_nontight",
            name="Three-Torus Cycle, One Chirality (Non-Tight)",
            V=12, E=54, F=36, genus=4, chi=-6, tori=3, rho=0, tight=False,
            cellsTotal=2606, scale=32, coordNote="Exact integer coordinates / 32 (16/2,606 cells give 12)",
            rawCoords=triB_nontight_int,
            coords=[[c / 32.0 for c in p] for p in triB_nontight_int],
            faces=triB_nontight_faces, faceTorus=triB_torus, ports=triB_ports,
        ),
        dict(
            id="diamond_tight",
            name="Diamond Plumbing, 15-Vertex Genus-5 (Tight)",
            V=15, E=69, F=46, genus=5, chi=-8, tori=4, rho=2, tight=True,
            cellsTotal=4384, scale=96, coordNote="Exact integer coordinates / 96 (4,384/4,384 cells = 12)",
            rawCoords=d_tight["coords"],
            coords=[[c / 96.0 for c in p] for p in d_tight["coords"]],
            faces=diam_tight_faces, faceTorus=diam_torus, ports=diam_ports,
        ),
        dict(
            id="diamond_nontight",
            name="Diamond Plumbing, 15-Vertex Genus-5 (Non-Tight)",
            V=15, E=69, F=46, genus=5, chi=-8, tori=4, rho=2, tight=False,
            cellsTotal=4382, scale=32, coordNote="Exact integer coordinates / 32 (782 give 14, 34 give 16)",
            rawCoords=d_nontight["coords"],
            coords=[[c / 32.0 for c in p] for p in d_nontight["coords"]],
            faces=diam_nontight_faces, faceTorus=diam_torus, ports=diam_ports,
        ),
    ]

    for s in specs:
        edges = unique_edges(s["faces"])
        links = build_links(s["faces"], s["V"])
        assert len(s["coords"]) == s["V"]
        assert len(edges) == s["E"]
        assert len(s["faces"]) == s["F"]
        assert s["V"] - s["E"] + s["F"] == s["chi"] == 2 - 2 * s["genus"]
        s["links"] = links
    return specs


def autodetect_source():
    candidates = sorted(glob.glob("plumbing_7vertex_torus_v1.1*.zip"))
    if candidates:
        return candidates[0]
    if Path("plumbing_7vertex_torus_v1.1").is_dir():
        return "plumbing_7vertex_torus_v1.1"
    if Path("code/engine.py").exists():
        return "."
    raise FileNotFoundError("Pass --input pointing to plumbing_7vertex_torus_v1.1.zip or extracted folder.")


def main():
    ap = argparse.ArgumentParser(description="Export certified plumbing meshes to STL, wireframe STL, OBJ, and JSON.")
    ap.add_argument("--input", default=None, help="Path to plumbing_7vertex_torus_v1.1.zip or extracted repo directory")
    ap.add_argument("--outdir", default="meshes", help="Output directory (default: meshes)")
    ap.add_argument("--size-mm", type=float, default=80.0, help="Target max bounding-box size in mm for STLs (default: 80)")
    ap.add_argument("--strut-mm", type=float, default=1.4, help="Wireframe edge strut radius in mm (default: 1.4)")
    ap.add_argument("--node-mm", type=float, default=2.4, help="Wireframe vertex sphere radius in mm (default: 2.4)")
    args = ap.parse_args()

    src = args.input or autodetect_source()
    outdir = Path(args.outdir)
    reader = ArchiveReader(src)
    try:
        surfaces = load_all_surfaces(reader)
    finally:
        reader.close()

    catalog = []
    for s in surfaces:
        sid = s["id"]
        coords_mm, bbox_mm, mm_scale = scale_to_mm(s["coords"], args.size_mm)
        edges = unique_edges(s["faces"])

        # 1. Solid watertight binary STL
        solid_tris = np.array([[coords_mm[a], coords_mm[b], coords_mm[c]] for a, b, c in s["faces"]], dtype=np.float64)
        solid_path = outdir / "solid" / f"{sid}_{int(round(args.size_mm))}mm.stl"
        write_binary_stl(solid_path, solid_tris, f"{sid} solid V={s['V']} F={s['F']} g={s['genus']} ({args.size_mm:.0f}mm)")

        # 2. 1-skeleton thickened wireframe binary STL
        wire_tris = build_wireframe_triangles(coords_mm, edges, args.strut_mm, args.node_mm)
        wire_path = outdir / "wireframe" / f"{sid}_wireframe_{int(round(args.size_mm))}mm.stl"
        write_binary_stl(wire_path, wire_tris, f"{sid} 1-skeleton E={s['E']} r={args.strut_mm}mm")

        # 3. Exact-coordinate OBJ
        obj_path = outdir / "obj" / f"{sid}.obj"
        write_obj(obj_path, s)

        # 4. Structured JSON metadata
        json_path = outdir / "json" / f"{sid}.json"
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(json.dumps(s, indent=2) + "\n", encoding="utf-8")

        entry = {
            "id": sid,
            "name": s["name"],
            "V": s["V"], "E": s["E"], "F": s["F"], "genus": s["genus"], "chi": s["chi"],
            "tight": s["tight"],
            "cellsTotal": s["cellsTotal"],
            "bbox_mm": [round(x, 2) for x in bbox_mm],
            "wireframe_triangles": int(len(wire_tris)),
            "files": {
                "solid_stl": str(solid_path.relative_to(outdir)),
                "wireframe_stl": str(wire_path.relative_to(outdir)),
                "obj": str(obj_path.relative_to(outdir)),
                "json": str(json_path.relative_to(outdir)),
            },
        }
        catalog.append(entry)
        print(
            f"[OK] {sid:30s} | V={s['V']:2d} E={s['E']:2d} F={s['F']:2d} g={s['genus']} "
            f"| bbox={[round(x,1) for x in bbox_mm]} mm | wire tris={len(wire_tris):,}"
        )

    (outdir / "catalog.json").write_text(json.dumps(catalog, indent=2) + "\n", encoding="utf-8")
    print(f"\nExported {len(catalog)} surfaces (32 mesh/data files + catalog.json) into {outdir}/")


if __name__ == "__main__":
    main()
