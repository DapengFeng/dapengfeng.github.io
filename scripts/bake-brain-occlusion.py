#!/usr/bin/env python3
"""Bake local ambient visibility from the checked-in anatomical geometry.

Maintenance-only dependencies (tested with Python 3.12): numpy==2.2.6,
scipy==1.15.3, trimesh==4.6.10, embreex==2.17.7.post6. Install in a temporary
environment; the site build and reader need none of these packages.

Uses a deterministic cosine-weighted hemisphere sequence. Cortex vertices see
both cortical hemispheres; hippocampal vertices see only the hippocampal pair.
This prevents hidden cortex from darkening the isolated-hippocampus view.
Output: 32 raw SHA-256 bytes of brain-mesh.bin, followed by one uint8 visibility
per vertex in manifest part order (255 = no occlusion within max-distance).
This changes shading, never the anatomical vertex positions or proportions.
"""

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import trimesh
from trimesh.ray.ray_pyembree import RayMeshIntersector


def load_parts(directory):
    manifest = json.loads((directory / "brain-mesh.json").read_text())
    data = (directory / "brain-mesh.bin").read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != manifest["sha256"]:
        raise ValueError("Mesh data does not match the recorded hash")
    parts = []
    for entry in manifest["parts"]:
        vertices = np.frombuffer(data, dtype="<f4", count=entry["vertexCount"] * 3,
                                 offset=entry["positionOffset"]).reshape(-1, 3).astype(np.float64)
        faces = np.frombuffer(data, dtype="<u4", count=entry["indexCount"],
                              offset=entry["indexOffset"]).reshape(-1, 3).astype(np.int64)
        if not np.isfinite(vertices).all() or faces.max() >= len(vertices):
            raise ValueError(f"Invalid mesh: {entry['id']}")
        mesh = trimesh.Trimesh(vertices=vertices, faces=faces, process=False)
        parts.append((entry["id"], mesh))
    return manifest, digest, parts


def cosine_sequence(count):
    # Hammersley sequence in the unit disk, lifted to a cosine-weighted hemisphere.
    inverse = []
    for value in range(count):
        fraction, result = .5, 0.0
        while value:
            result += (value & 1) * fraction
            value >>= 1
            fraction *= .5
        inverse.append(result)
    radius = np.sqrt((np.arange(count) + .5) / count)
    angle = 2 * np.pi * np.asarray(inverse)
    return np.column_stack((radius * np.cos(angle), radius * np.sin(angle),
                            np.sqrt(1 - radius * radius)))


def basis(normals):
    # Frisvad's basis avoids an arbitrary axis switch across most of the surface.
    nx, ny, nz = normals.T
    a = 1 / np.maximum(1 + nz, 1e-8)
    b = -nx * ny * a
    tangent = np.column_stack((1 - nx * nx * a, b, -nx))
    bitangent = np.column_stack((b, 1 - ny * ny * a, -ny))
    south = nz < -.9999999
    tangent[south] = [0, -1, 0]
    bitangent[south] = [-1, 0, 0]
    return tangent, bitangent


def bake(mesh, obstacle, sequence, distance, offset, batch):
    tracer = RayMeshIntersector(obstacle, scale_to_box=False)
    triangle_normals = obstacle.face_normals
    triangle_points = obstacle.triangles[:, 0]
    normals = mesh.vertex_normals.copy()
    lengths = np.linalg.norm(normals, axis=1)
    if np.any(lengths < 1e-8):
        raise ValueError("Mesh contains a vertex without a usable surface normal")
    normals /= lengths[:, None]
    samples = len(sequence)
    visibility = np.empty(len(mesh.vertices), dtype=np.float64)
    for start in range(0, len(mesh.vertices), batch):
        end = min(start + batch, len(mesh.vertices))
        normal = normals[start:end]
        tangent, bitangent = basis(normal)
        directions = (tangent[:, None, :] * sequence[None, :, 0, None]
                      + bitangent[:, None, :] * sequence[None, :, 1, None]
                      + normal[:, None, :] * sequence[None, :, 2, None]).reshape(-1, 3)
        origins = np.repeat(mesh.vertices[start:end] + normal * offset, samples, axis=0)
        first = tracer.intersects_first(origins, directions)
        hits = np.flatnonzero(first >= 0)
        blocked = np.zeros(len(first), dtype=bool)
        if len(hits):
            hit_normals = triangle_normals[first[hits]]
            denom = np.einsum("ij,ij->i", hit_normals, directions[hits])
            numer = np.einsum("ij,ij->i", hit_normals,
                              triangle_points[first[hits]] - origins[hits])
            ray_distance = np.divide(numer, denom, out=np.full_like(numer, np.inf),
                                     where=np.abs(denom) > 1e-10)
            blocked[hits] = (ray_distance >= 0) & (ray_distance <= distance)
        visibility[start:end] = 1 - blocked.reshape(-1, samples).mean(axis=1)
    return np.rint(visibility * 255).astype(np.uint8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path,
                        default=Path(__file__).resolve().parents[1] / "content/assets/memory")
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--max-distance", type=float, default=.12)
    parser.add_argument("--offset", type=float, default=.0006)
    parser.add_argument("--batch", type=int, default=4096)
    args = parser.parse_args()
    if args.samples < 4 or args.batch < 1 or not 0 < args.offset < args.max_distance:
        parser.error("Use samples >= 4, batch >= 1 and 0 < offset < max-distance")
    started = time.perf_counter()
    manifest, digest, parts = load_parts(args.directory)
    cortex = trimesh.util.concatenate([mesh for name, mesh in parts if "cortex" in name])
    hippocampi = trimesh.util.concatenate([mesh for name, mesh in parts if "hippocampus" in name])
    sequence = cosine_sequence(args.samples)
    output = [bytes.fromhex(digest)]
    print(f"Mesh {digest}; {args.samples} deterministic cosine-weighted rays/vertex; "
          f"distance {args.max_distance}; offset {args.offset}", flush=True)
    for name, mesh in parts:
        part_started = time.perf_counter()
        obstacle = cortex if "cortex" in name else hippocampi
        values = bake(mesh, obstacle, sequence, args.max_distance, args.offset, args.batch)
        output.append(values.tobytes())
        quantiles = np.quantile(values / 255, [0, .05, .5, .95, 1])
        print(f"{name}: {len(values):,} vertices; visibility min/p05/median/p95/max "
              + "/".join(f"{v:.3f}" for v in quantiles)
              + f"; {time.perf_counter() - part_started:.1f}s", flush=True)
    # Refuse to bind this bake to a mesh that changed while rays were running.
    if hashlib.sha256((args.directory / "brain-mesh.bin").read_bytes()).hexdigest() != digest:
        raise ValueError("Mesh changed during baking; no output written")
    data = b"".join(output)
    expected = 32 + sum(part["vertexCount"] for part in manifest["parts"])
    if len(data) != expected:
        raise ValueError("Unexpected visibility byte count")
    path = args.directory / "brain-occlusion.bin"
    path.write_bytes(data)
    print(f"Wrote {path}: {len(data):,} bytes in {time.perf_counter() - started:.1f}s; "
          f"sha256={hashlib.sha256(data).hexdigest()}", flush=True)


if __name__ == "__main__":
    main()
