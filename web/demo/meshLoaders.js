// Mesh upload + drag & drop with a small format registry built on three's loaders.
//
// Each entry maps a file extension to a parse function returning a
// BufferGeometry or Object3D hierarchy; `extractGeometries` flattens the latter
// so the caller always gets one merged, indexed geometry with plain Float32
// position/normal/uv attributes.

import * as THREE from 'three';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';
import { OBJLoader } from 'three/examples/jsm/loaders/OBJLoader.js';
import { PLYLoader } from 'three/examples/jsm/loaders/PLYLoader.js';
import { STLLoader } from 'three/examples/jsm/loaders/STLLoader.js';
import { FBXLoader } from 'three/examples/jsm/loaders/FBXLoader.js';
import { mergeGeometries } from 'three/examples/jsm/utils/BufferGeometryUtils.js';

export const SUPPORTED_EXTENSIONS = ['obj', 'gltf', 'glb', 'ply', 'stl', 'fbx'];

// glTF is Y-up (three's default) but its UV V axis is flipped relative to the
// OBJ/FBX convention, so callers auto-enable the "flip UV V" toggle for it.
const FLIP_V_BY_DEFAULT = new Set(['gltf', 'glb']);

const registry = {
  // OBJLoader.parse(text) is synchronous and returns a Group.
  obj: (buffer) => new OBJLoader().parse(new TextDecoder().decode(buffer)),
  // PLYLoader.parse(data) accepts an ArrayBuffer (ASCII or binary).
  ply: (buffer) => new PLYLoader().parse(buffer),
  // STLLoader.parse(data) accepts an ArrayBuffer (ASCII or binary).
  stl: (buffer) => new STLLoader().parse(buffer),
  // FBXLoader.parse(buffer, path) is synchronous.
  fbx: (buffer, path) => new FBXLoader().parse(buffer, path),
  // GLTFLoader.parse takes a callback; it handles both JSON .gltf and .glb.
  gltf: (buffer, path) => new Promise((resolve, reject) => {
    new GLTFLoader().parse(buffer, path, (gltf) => resolve(gltf.scene), reject);
  }),
  glb: (buffer, path) => new Promise((resolve, reject) => {
    new GLTFLoader().parse(buffer, path, (gltf) => resolve(gltf.scene), reject);
  }),
};

// Apply a node's world transform to a geometry so a merged multi-mesh file
// keeps every part in place.
function bakeTransform(geometry, matrix) {
  const g = geometry.clone();
  g.applyMatrix4(matrix);
  return g;
}

// Flatten an Object3D (or return a lone BufferGeometry) into geometries.
function extractGeometries(object) {
  if (object.isBufferGeometry) return [object];

  const geometries = [];
  object.updateMatrixWorld(true);
  object.traverse((node) => {
    if (!node.isMesh || !node.geometry) return;
    if (!node.geometry.getAttribute('position')) return;
    geometries.push(bakeTransform(node.geometry, node.matrixWorld));
  });
  return geometries;
}

// Strip to position/normal/uv, non-interleaved, Float32, always indexed.
function normalizeGeometryAttributes(geometry) {
  const out = new THREE.BufferGeometry();
  const position = geometry.getAttribute('position');
  if (!position) throw new Error('Mesh has no position attribute');

  out.setAttribute('position', new THREE.Float32BufferAttribute(
    new Float32Array(position.array.buffer, position.array.byteOffset, position.count * 3), 3));

  const normal = geometry.getAttribute('normal');
  if (normal) {
    out.setAttribute('normal', new THREE.Float32BufferAttribute(
      new Float32Array(normal.array.buffer, normal.array.byteOffset, normal.count * 3), 3));
  }

  const uv = geometry.getAttribute('uv');
  if (uv) {
    out.setAttribute('uv', new THREE.Float32BufferAttribute(
      new Float32Array(uv.array.buffer, uv.array.byteOffset, uv.count * 2), 2));
  }

  if (geometry.index) {
    out.setIndex(new THREE.BufferAttribute(new Uint32Array(geometry.index.array), 1));
  } else {
    // Non-indexed input: synthesize the identity index so downstream code can
    // assume every geometry is indexed.
    const idx = new Uint32Array(position.count);
    for (let i = 0; i < idx.length; i++) idx[i] = i;
    out.setIndex(new THREE.BufferAttribute(idx, 1));
  }

  return out;
}

// Ensure a single, well-defined set of attributes exists before comparison.
function finalizeGeometry(geometry) {
  const g = new THREE.BufferGeometry();
  const position = geometry.getAttribute('position');
  g.setAttribute('position', new THREE.Float32BufferAttribute(
    new Float32Array(position.array), 3));

  if (geometry.getAttribute('normal')) {
    g.setAttribute('normal', new THREE.Float32BufferAttribute(
      new Float32Array(geometry.getAttribute('normal').array), 3));
  } else {
    g.computeVertexNormals();
  }

  if (geometry.getAttribute('uv')) {
    g.setAttribute('uv', new THREE.Float32BufferAttribute(
      new Float32Array(geometry.getAttribute('uv').array), 2));
  }

  if (geometry.index) {
    g.setIndex(new THREE.BufferAttribute(new Uint32Array(geometry.index.array), 1));
  }

  return g;
}

export function loadMeshFromBuffer(buffer, filename) {
  const ext = filename.split('.').pop().toLowerCase();
  const parse = registry[ext];
  if (!parse) {
    throw new Error(`Unsupported format ".${ext}". Use one of: ${SUPPORTED_EXTENSIONS.join(', ')}`);
  }

  const basePath = filename.includes('/') ? filename.slice(0, filename.lastIndexOf('/') + 1) : '';

  return Promise.resolve(parse(buffer, basePath)).then((result) => {
    const geometries = extractGeometries(result);
    if (geometries.length === 0) {
      throw new Error('No triangle mesh found in this file');
    }

    const normalized = geometries.map(normalizeGeometryAttributes);
    const merged = normalized.length === 1 ? normalized[0] : mergeGeometries(normalized, false);
    if (!merged) {
      throw new Error('Could not merge the file\'s meshes into one geometry');
    }

    return {
      geometry: finalizeGeometry(merged),
      flipV: FLIP_V_BY_DEFAULT.has(ext),
      extension: ext,
    };
  });
}

// Load a File selected by the input or dropped onto the page.
export async function loadMeshFromFile(file) {
  return loadMeshFromBuffer(await file.arrayBuffer(), file.name);
}
