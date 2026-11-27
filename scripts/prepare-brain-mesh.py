#!/usr/bin/env python3
"""Prepare the checked-in FreeSurfer fsaverage anatomy; not a site-build step.

Dependencies and data license: content/assets/memory/README.md.
The cortex and segmented hippocampi share FreeSurfer surface RAS coordinates.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request
import zipfile

import nibabel as nib
from nibabel.freesurfer.io import read_geometry, read_label
import numpy as np
from scipy.sparse import coo_matrix
from skimage.measure import marching_cubes

ARCHIVE_URL = 'https://github.com/mne-tools/mne-data/releases/download/fsaverage-1.1/fsaverage-root.zip'
ARCHIVE_SHA256 = '17b579e5102c75ce1b8b6a1194abdee9ee75aea5bcac33ad77acf3d77b232c16'
SOURCE_HASHES = {
    'surf/lh.pial': '9cb004f61a2eeb977b1b595ad6de6656afdfc1f37ade0c00a8dde91e990a0f29',
    'label/lh.cortex.label': 'e08216c1a840f0c192ac63c212fbbe12efc7e9731faa64a45083a098746b928a',
    'surf/rh.pial': '4f752701f74c1626ee3b6239046b9aa793ca4e87c6ae9a6b74a233c04e651212',
    'label/rh.cortex.label': '432e9ce95e095c066dae2ed2fb3e6c0c67af6e77d8f52ba2d3b560b4fc50b87f',
    'mri/aseg.mgz': 'b55ef817e5e5bd1a3d76d4a2305283eef16fbff199ead3d840dd4b0fa8205e48',
}
MATRIX = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]], dtype=float)
SMOOTHING_PAIRS = 10


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source_files(args):
    if args.source_dir:
        source = args.source_dir
    else:
        args.cache_dir.mkdir(parents=True, exist_ok=True)
        archive = args.cache_dir / 'fsaverage-root.zip'
        if not archive.exists():
            # Respect the caller's proxy configuration without changing it.
            with urllib.request.urlopen(ARCHIVE_URL, timeout=60) as response:
                archive.write_bytes(response.read())
        if digest(archive.read_bytes()) != ARCHIVE_SHA256:
            raise ValueError('Source archive SHA-256 does not match the recorded release')
        source = args.cache_dir / 'fsaverage'
        with zipfile.ZipFile(archive) as package:
            # Extract only fixed expected files, never arbitrary archive paths.
            for relative in SOURCE_HASHES:
                target = source / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(package.read('fsaverage/' + relative))
    records = []
    for relative, expected in SOURCE_HASHES.items():
        data = (source / relative).read_bytes()
        if digest(data) != expected:
            raise ValueError(f'Source SHA-256 mismatch: {relative}')
        records.append({'path': relative, 'bytes': len(data), 'sha256': expected})
    return source, records


def volume(vertices, faces):
    return abs(float(np.einsum('ij,ij->i', vertices[faces[:, 0]],
        np.cross(vertices[faces[:, 1]], vertices[faces[:, 2]])).sum()) / 6)


def hippocampus(data, affine, label):
    vertices, faces, _, _ = marching_cubes((data == label).astype(np.float32),
        level=.5, gradient_direction='ascent')
    vertices = nib.affines.apply_affine(affine, vertices)
    original = vertices.copy()
    # This reduces 1 mm voxel staircasing. It adds no anatomical information.
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edges = np.unique(np.concatenate([edges, edges[:, ::-1]]), axis=0)
    adjacency = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])),
        shape=(len(vertices), len(vertices))).tocsr()
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    for _ in range(SMOOTHING_PAIRS):
        for factor in [.5, -.53]:
            vertices += factor * (adjacency @ vertices / degree[:, None] - vertices)
    original_volume, final_volume = volume(original, faces), volume(vertices, faces)
    displacement = np.linalg.norm(vertices - original, axis=1)
    change = abs(final_volume / original_volume - 1)
    if change >= .02 or displacement.max() >= 1:
        raise ValueError('Hippocampal smoothing exceeded 2% volume / 1 mm displacement limit')
    if np.einsum('ij,ij->i', vertices[faces[:, 0]],
            np.cross(vertices[faces[:, 1]], vertices[faces[:, 2]])).sum() < 0:
        faces = faces[:, [0, 2, 1]]
    metrics = {'sourceVolumeMm3': original_volume, 'smoothedVolumeMm3': final_volume,
        'volumeChangePercent': (final_volume / original_volume - 1) * 100,
        'maxVertexDisplacementMm': float(displacement.max()),
        'meanVertexDisplacementMm': float(displacement.mean())}
    return vertices, faces, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, help='Existing fsaverage directory with surf/, label/, mri/')
    parser.add_argument('--cache-dir', type=Path, default=Path('/tmp/fsaverage-brain'))
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1] / 'content/assets/memory')
    args = parser.parse_args()
    source, files = source_files(args)
    raw, smoothing = {}, {}
    for side, hemisphere in [('left', 'lh'), ('right', 'rh')]:
        vertices, faces = read_geometry(source / 'surf' / f'{hemisphere}.pial')
        cortex = read_label(source / 'label' / f'{hemisphere}.cortex.label').astype(int)
        keep = np.zeros(len(vertices), dtype=bool)
        keep[cortex] = True
        # Pial meshes include an artificial medial closure. Exclude it using
        # the same template's anatomical cortex mask, rather than filling holes.
        faces = faces[np.all(keep[faces], axis=1)]
        used, inverse = np.unique(faces, return_inverse=True)
        raw[side + '-cortex'] = (vertices[used], inverse.reshape(-1, 3))
    segmentation = nib.load(source / 'mri/aseg.mgz')
    data = np.asanyarray(segmentation.dataobj)
    # Use tkrRAS, not the scanner-RAS affine: pial surfaces use surface RAS.
    affine = segmentation.header.get_vox2ras_tkr()
    for side, label in [('left', 17), ('right', 53)]:
        vertices, faces, metrics = hippocampus(data, affine, label)
        raw[side + '-hippocampus'] = (vertices, faces)
        smoothing[side] = metrics
    outer = np.concatenate([raw['left-cortex'][0], raw['right-cortex'][0]])
    center = (outer.min(0) + outer.max(0)) / 2
    scale = 2 / np.max(outer.max(0) - outer.min(0))
    blobs, parts, offset = [], [], 0
    for identifier, (vertices, faces) in raw.items():
        vertices = ((vertices - center) @ MATRIX.T * scale).astype('<f4')
        faces = faces.astype('<u4')
        if not np.isfinite(vertices).all() or faces.max() >= len(vertices):
            raise ValueError(f'Invalid geometry: {identifier}')
        area = np.linalg.norm(np.cross(vertices[faces[:, 1]] - vertices[faces[:, 0]],
            vertices[faces[:, 2]] - vertices[faces[:, 0]]), axis=1)
        degenerate = int(np.sum(area == 0))
        faces = faces[area > 0]  # Four zero-area source pial faces are not renderable.
        vb, fb = vertices.tobytes(), faces.tobytes()
        parts.append({'id': identifier, 'positionOffset': offset, 'vertexCount': len(vertices),
            'indexOffset': offset + len(vb), 'indexCount': faces.size,
            'bounds': {'min': vertices.min(0).tolist(), 'max': vertices.max(0).tolist()},
            'removedDegenerateTriangles': degenerate})
        blobs.extend([vb, fb])
        offset += len(vb) + len(fb)
    buffer = b''.join(blobs)
    compressed = gzip.compress(buffer, compresslevel=9, mtime=0)
    manifest = {'version': 2, 'buffer': 'brain-mesh.bin', 'compressedBuffer': 'brain-mesh.bin.gz',
        'byteOrder': 'little-endian', 'positionType': 'float32', 'indexType': 'uint32',
        'byteLength': len(buffer), 'sha256': digest(buffer), 'compressedBytes': len(compressed),
        'compressedSha256': digest(compressed), 'parts': parts,
        'source': {'name': 'FreeSurfer fsaverage (FreeSurfer 6 template via MNE fsaverage-1.1)',
            'url': ARCHIVE_URL, 'archiveSha256': ARCHIVE_SHA256,
            'license': 'FreeSurfer Software License Agreement v1.0, February 2011',
            'licenseUrl': 'https://www.freesurfer.net/fswiki/FreeSurferSoftwareLicense',
            'attribution': 'FreeSurfer fsaverage, The General Hospital Corporation; distributed by MNE-Python'},
        'transform': {'sourceAxes': ['right', 'anterior', 'superior'], 'sourceUnit': 'mm',
            'outputAxes': ['right', 'superior', 'posterior'], 'centerSourceMm': center.tolist(),
            'matrix': MATRIX.tolist(), 'scale': float(scale), 'asegVox2rasTkr': affine.tolist()},
        'processing': {'corticalDecimation': False,
            'medialWallRemoved': 'retain triangles only if all three vertices are in hemisphere cortex.label',
            'hippocampusLabels': [17, 53], 'segmentationVoxelMm': list(map(float, segmentation.header.get_zooms()[:3])),
            'hippocampusExtraction': 'marching cubes at 0.5; voxel-to-tkrRAS',
            'smoothing': {'method': 'Taubin', 'pairs': SMOOTHING_PAIRS, 'lambda': .5, 'mu': -.53,
                'maxAllowedVolumeChangePercent': 2, 'maxAllowedDisplacementMm': 1, 'measurements': smoothing},
            'note': 'MRI-derived group reference anatomy. Smoothing does not add anatomical detail; this is not an individual scan or a functional map.'},
        'files': files}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / 'brain-mesh.bin').write_bytes(buffer)
    (args.output / 'brain-mesh.bin.gz').write_bytes(compressed)
    (args.output / 'brain-mesh.json').write_text(json.dumps(manifest, indent=2) + '\n')
    for part in parts:
        print(part['id'], part['vertexCount'], 'vertices', part['indexCount'] // 3, 'triangles')
    print(f'Raw {len(buffer):,} bytes / gzip {len(compressed):,}; SHA-256 {manifest["sha256"]}')


if __name__ == '__main__':
    main()
