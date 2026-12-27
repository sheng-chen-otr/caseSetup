#!/usr/bin/env bash
# buildStokesMesh.sh -- build StokesMesh (C++ meshers + standalone stokesmesh Rust CLI)
# against ESI/OpenCFD OpenFOAM (v2112+) with zero collision with built-in libmeshLibrary.so.
#
# Usage:
#   STOKESMESH_SRC=/path/to/StokesMesh ./meshUtilities/buildStokesMesh.sh
#   (if STOKESMESH_SRC is unset, clones https://github.com/dhanninacs/StokesMesh.git into a temp build dir)
#
# Optional env vars:
#   STOKESMESH_PREFIX   Install root (default: <caseSetup>/thirdParty/stokesmesh)
#   STOKESMESH_BUILD    Scratch build dir (default: /tmp/stokesmesh_build_esi)
#   STOKESMESH_JOBS     Parallel compile jobs (default: 4)
#   STOKESMESH_REF      Git ref/tag/branch to clone when STOKESMESH_SRC is unset (default: main)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXEC_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PREFIX="${STOKESMESH_PREFIX:-$EXEC_DIR/thirdParty/stokesmesh}"
BUILD="${STOKESMESH_BUILD:-/tmp/stokesmesh_build_esi}"
JOBS="${STOKESMESH_JOBS:-4}"
REF="${STOKESMESH_REF:-main}"

if [[ -z "${WM_PROJECT_DIR:-}" ]]; then
    echo "ERROR: OpenFOAM environment is not sourced (WM_PROJECT_DIR is unset)." >&2
    exit 1
fi

mkdir -p "$PREFIX/bin" "$PREFIX/lib" "$BUILD"

if [[ -n "${STOKESMESH_SRC:-}" ]]; then
    SRC="$STOKESMESH_SRC"
else
    if [[ ! -d "$BUILD/src/.git" ]]; then
        echo "Cloning StokesMesh ($REF) into $BUILD/src..."
        git clone --depth 1 --branch "$REF" https://github.com/dhanninacs/StokesMesh.git "$BUILD/src"
    fi
    SRC="$BUILD/src"
fi

WORK="$BUILD/work"
rm -rf "$WORK"
mkdir -p "$WORK"
cp -a "$SRC/meshLibrary" "$WORK/meshLibrary"
cp -a "$SRC/executables" "$WORK/executables"
cp -a "$SRC/utilities" "$WORK/utilities"

echo "Applying OpenFOAM-ESI (v2112+) compatibility shims..."
WORK="$WORK" PREFIX="$PREFIX" python3 - << 'PY'
import glob
import os
import re

work = os.environ["WORK"]
prefix = os.environ["PREFIX"]
ml = os.path.join(work, "meshLibrary")

# 1. Strip '#' comment lines in Make/options and Make/files
for mf in [os.path.join(ml, "Make/options"), os.path.join(ml, "Make/files")]:
    with open(mf, "r") as f:
        lines = f.readlines()
    with open(mf, "w") as f:
        f.writelines(l for l in lines if not l.lstrip().startswith("#"))

# 2. Rename output library to libstokesMeshLibrary to avoid colliding with OpenFOAM's libmeshLibrary.so
files_p = os.path.join(ml, "Make/files")
with open(files_p, "r") as f:
    txt = f.read()
txt = txt.replace("libmeshLibrary", "libstokesMeshLibrary")
with open(files_p, "w") as f:
    f.write(txt)

# 3. Add surfMesh and fileFormats include paths
opt_p = os.path.join(ml, "Make/options")
with open(opt_p, "r") as f:
    txt = f.read()
txt = txt.replace(
    "-I$(LIB_SRC)/triSurface/lnInclude",
    "-I$(LIB_SRC)/surfMesh/lnInclude -I$(LIB_SRC)/fileFormats/lnInclude -I$(LIB_SRC)/triSurface/lnInclude",
)
with open(opt_p, "w") as f:
    f.write(txt)

# 4. Patch C++ Foundation-vs-ESI API shims across meshLibrary
repls = [
    (re.compile(r"\brootVSmall\b"), "ROOTVSMALL"),
    (re.compile(r"\bvSmall\b"), "VSMALL"),
    (re.compile(r"\brootSmall\b"), "ROOTSMALL"),
    (re.compile(r"\brootVGreat\b"), "ROOTVGREAT"),
    (re.compile(r"\bvGreat\b"), "VGREAT"),
]
for p in glob.glob(os.path.join(ml, "**/*"), recursive=True):
    if os.path.islink(p) or not p.endswith((".H", ".C")):
        continue
    with open(p, "r") as f:
        s = f.read()
    orig = s
    s = s.replace("contiguous<T>()", "is_contiguous<T>::value")
    # Do NOT specialize Foam::is_contiguous<cfMeshStruct> to true_type:
    # OpenFOAM v2606 ListPolicy triggers 256-byte aligned new[]/delete[] for contiguous
    # types, which causes free(): invalid pointer inside preMapVertices().
    s = re.sub(
        r"template<>\s*inline\s+bool\s+contiguous<(\w+)>\(\)\s*\{[^}]*return\s+true;[^}]*\}",
        r"// contiguous<\1> omitted for OpenFOAM ESI v2606 ListPolicy compatibility",
        s,
        flags=re.S,
    )
    s = re.sub(
        r"inline\s+bool\s+contiguous<(\w+)>\(\)\s*\{[^}]*return\s+true;[^}]*\}",
        r"// contiguous<\1> omitted for OpenFOAM ESI v2606 ListPolicy compatibility",
        s,
        flags=re.S,
    )
    if p.endswith(".C"):
        s = re.sub(r"findStrings\(([^,]+),\s*([^)]+)\)", r"findStrings(regExp(\1), \2)", s)
        s = s.replace("dictionaryConstructorTable::iterator cstrIter =", "auto cstrIter =")
        s = s.replace("dictionaryConstructorTablePtr_->find(", "dictionaryConstructorTablePtr_->cfind(")
        s = s.replace("cstrIter()", "cstrIter.val()")
        s = re.sub(
            r"((?:const\s+)?fileName\s+\w+\s*=\s*)(\w+\.lookup\(\"[^\"]+\"\))",
            r"\1fileName(\2)",
            s,
        )
    s = s.replace("tria.area()", "tria.areaNormal()")
    s = s.replace("tet.circumSphere().first()", "tet.circumCentre()")
    s = s.replace("tet.circumSphere().second()", "tet.circumRadius()")
    s = s.replace(").area();", ").areaNormal();")
    s = s.replace(".area(", ".areaNormal(")
    s = s.replace("pn(0,5)", "pn.substr(0,5)")
    for rx, rep in repls:
        s = rx.sub(rep, s)
    if p.endswith(("findCellsIntersectingSurface.C", "triSurfaceImportSurfaceAsSubset.C")):
        if '#include "demandDrivenData.H"' not in s:
            s = '#include "demandDrivenData.H"\n' + s
    if p.endswith("meshOctreeCreatorCreateOctreeBoxes.C"):
        if '#include "Switch.H"' not in s:
            s = '#include "Switch.H"\n' + s
    if p.endswith("refineBoundaryLayersCells.C"):
        s = re.sub(r"\bsmall\b", "SMALL", s)
    if p.endswith("cartesianMeshGenerator.C"):
        s = re.sub(r"(?<![A-Za-z0-9_])small(?![A-Za-z0-9_])", "SMALL", s)
    if p.endswith("polyMeshGenModifierZipUpCells.C"):
        s = s.replace(
            "edgesToInsert[nEdgesToInsert] = pointChain;",
            "{ labelList tmpChain(pointChain.size()); label tmpI = 0; for (const label v : pointChain) tmpChain[tmpI++] = v; edgesToInsert[nEdgesToInsert] = tmpChain; }",
        )
    if s != orig:
        with open(p, "w") as f:
            f.write(s)

# 5. Link executables against libstokesMeshLibrary with rpath
for opt in [
    os.path.join(work, "executables/cartesianMesh/Make/options"),
    os.path.join(work, "utilities/surfaceFeatureEdges/Make/options"),
]:
    with open(opt, "r") as f:
        txt = f.read()
    txt = txt.replace("-ltriSurface", "-lsurfMesh -lfileFormats")
    txt = txt.replace("-lmeshLibrary", f"-lstokesMeshLibrary -Wl,-rpath,{prefix}/lib")
    with open(opt, "w") as f:
        f.write(txt)
PY

echo "Building libstokesMeshLibrary.so, cartesianMesh, and surfaceFeatureEdges..."
export FOAM_USER_LIBBIN="$PREFIX/lib"
export FOAM_USER_APPBIN="$PREFIX/bin"
export WM_NCOMPPROCS="$JOBS"
(
    cd "$WORK"
    wmake -j "$JOBS" libso meshLibrary
    wmake executables/cartesianMesh
    wmake utilities/surfaceFeatureEdges
)

if command -v rustc >/dev/null 2>&1; then
    echo "Building standalone stokesmesh Rust CLI..."
    RUST_VER="$(rustc --version | awk '{print $2}')"
    RUST_MINOR="$(echo "$RUST_VER" | cut -d. -f2)"
    if [[ "$RUST_MINOR" -ge 82 ]] && command -v cargo >/dev/null 2>&1; then
        cargo build --release --manifest-path "$SRC/rust/Cargo.toml"
        cp "${CARGO_TARGET_DIR:-$SRC/rust/target}/release/stokesmesh" "$PREFIX/bin/stokesmesh"
    else
        echo "Detected rustc $RUST_VER (< 1.82); applying backport shims in $BUILD/rust_compat..."
        rm -rf "$BUILD/rust_compat"
        cp -a "$SRC/rust/src" "$BUILD/rust_compat"
        BUILD="$BUILD" python3 - << 'PY'
import glob
import os
import re

root = os.path.join(os.environ["BUILD"], "rust_compat")
for p in glob.glob(os.path.join(root, "**/*.rs"), recursive=True):
    with open(p, "r") as f:
        s = f.read()
    s = s.replace('env!("CARGO_PKG_VERSION")', '"0.1.0"')
    s = re.sub(r"\b0\.\.256\b", "0..=255", s)
    s = re.sub(r"std::iter::repeat_n\(([^,]+),\s*([^)]+)\)", r"std::iter::repeat(\1).take(\2)", s)
    s = s.replace(".is_none_or(", ".map_or(true, ")
    with open(p, "w") as f:
        f.write(s)

def add_after_docs(path, snippet):
    with open(path, "r") as f:
        lines = f.readlines()
    i = 0
    while i < len(lines) and lines[i].lstrip().startswith("//!"):
        i += 1
    lines.insert(i, "\n" + snippet + "\n")
    with open(path, "w") as f:
        f.writelines(lines)

trait = """pub(crate) struct ChunkByCompat<'a, T, F> { slice: &'a [T], pred: F }
impl<'a, T, F: FnMut(&T, &T) -> bool> Iterator for ChunkByCompat<'a, T, F> {
    type Item = &'a [T];
    fn next(&mut self) -> Option<Self::Item> {
        if self.slice.is_empty() { return None; }
        let mut n = 1;
        while n < self.slice.len() && (self.pred)(&self.slice[n - 1], &self.slice[n]) { n += 1; }
        let (h, t) = self.slice.split_at(n);
        self.slice = t;
        Some(h)
    }
}
pub(crate) trait ChunkByExt<T> { fn chunk_by<F: FnMut(&T, &T) -> bool>(&self, pred: F) -> ChunkByCompat<'_, T, F>; }
impl<T> ChunkByExt<T> for [T] {
    fn chunk_by<F: FnMut(&T, &T) -> bool>(&self, pred: F) -> ChunkByCompat<'_, T, F> { ChunkByCompat { slice: self, pred } }
}"""
add_after_docs(os.path.join(root, "main.rs"), trait)
for rel in ("check.rs", "fill/mod.rs", "insert.rs", "skin.rs", "surface.rs", "tidy.rs"):
    add_after_docs(os.path.join(root, rel), "use crate::ChunkByExt;")
PY
        rustc --edition 2021 -O "$BUILD/rust_compat/main.rs" -o "$PREFIX/bin/stokesmesh"
    fi
else
    echo "WARNING: rustc not found; skipping standalone stokesmesh CLI." >&2
fi

echo "Done. Installed StokesMesh binaries to $PREFIX/bin:"
ls -lh "$PREFIX/bin"
