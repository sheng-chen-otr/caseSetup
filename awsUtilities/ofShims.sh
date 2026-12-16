#!/bin/bash
# Copyright (c) 2026 Zhi Sheng Chen
#
# Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
# You may not use this file except in compliance with the License. Any
# commercial use requires a separate commercial license from the copyright
# holder.
#
# You may obtain a copy of the License at:
#     https://polyformproject.org/licenses/noncommercial/1.0.0
#
# Or see the LICENSE file in the root of this repository.
#
# This software is provided "as is", without warranty of any kind, express or
# implied. See the License for the specific language governing permissions
# and limitations.

#writes node-local .sif staging helper (ofStageSif) and PATH shims (no runtime bashrc sourcing)
set -euo pipefail

SHIM_DIR="${1:-${OF_SHIM_DIR:-/fsx/of/bin}}"
mkdir -p "$SHIM_DIR"

cat > "$SHIM_DIR/ofStageSif" <<'STAGE_EOF'
#!/bin/bash
#stage openfoam2412.sif once per physical node to /tmp with atomic rename
set -euo pipefail

SRC="${OF_SIF_SRC:-/fsx/of/openfoam2412.sif}"
DST="${OF_SIF_LOCAL:-/tmp/openfoam2412.sif}"
LOCK="${OF_SIF_LOCK:-${DST}.lock}"
STAMP="${DST}.stamp"

if [ ! -f "$SRC" ]; then
    echo "ERROR: container image not found at $SRC" >&2
    exit 1
fi

srcStamp=$(stat -c '%s:%Y' "$SRC" 2>/dev/null || echo "")

_stage_copy() {
    if [ -f "$DST" ] && [ -f "$STAMP" ] && [ -n "$srcStamp" ] && [ "$(cat "$STAMP" 2>/dev/null || true)" = "$srcStamp" ]; then
        return 0
    fi
    mkdir -p "$(dirname "$DST")"
    local tmp="${DST}.tmp.$$"
    trap 'rm -f "$tmp"' EXIT
    cp -f "$SRC" "$tmp"
    chmod 0755 "$tmp" || true
    mv -f "$tmp" "$DST"
    trap - EXIT
    printf '%s\n' "$srcStamp" > "$STAMP"
}

if command -v flock >/dev/null 2>&1; then
    mkdir -p "$(dirname "$LOCK")"
    exec 9>"$LOCK"
    flock 9
    _stage_copy
else
    _stage_copy
fi
STAGE_EOF
chmod 0755 "$SHIM_DIR/ofStageSif"

TOOLS=(
    blockMesh surfaceFeatureExtract snappyHexMesh surfaceFeatureEdges
    cartesianMesh reconstructParMesh improveMeshQuality renumberMesh
    topoSet checkMesh decomposePar reconstructPar redistributePar
    createZeroDirectory createBaffles moveDynamicMesh mapFieldsPar
    remeshMassFix rhoPimpleFoam pimpleFoam buoyantPimpleFoam
    rhoSimpleFoam buoyantSimpleFoam simpleFoam
    foamDictionary foamToEnsight wmake wclean
    pvbatch ffmpeg s5cmd osu_bw osu_latency
)

for tool in "${TOOLS[@]}" ofPython; do
    cmd="$tool"
    if [ "$tool" = "ofPython" ]; then
        cmd="python3"
    fi
    extraPre=""
    if [ "$tool" = "improveMeshQuality" ]; then
        extraPre='
if [ -f constant/polyMesh/faces ] && grep -q "faceCompactList" constant/polyMesh/faces 2>/dev/null && [ -f system/controlDict ]; then
    _ctrlBak=$(mktemp)
    cp -f system/controlDict "$_ctrlBak"
    trap '\''mv -f "$_ctrlBak" system/controlDict'\'' EXIT
    sed -i -E "s/^([[:space:]]*writeFormat[[:space:]]+)binary([[:space:]]*;)/\\1ascii\\2/" system/controlDict
    "${APPTAINER_BIN:-apptainer}" exec "${BIND_ARGS[@]}" --env "WM_PROJECT_USER_DIR=${WM_PROJECT_USER_DIR:-/fsx/of/user-v2412}" "$SIF" foamFormatConvert -constant >/dev/null
    rc=0
    "${APPTAINER_BIN:-apptainer}" exec "${BIND_ARGS[@]}" --env "WM_PROJECT_USER_DIR=${WM_PROJECT_USER_DIR:-/fsx/of/user-v2412}" "$SIF" improveMeshQuality "$@" || rc=$?
    mv -f "$_ctrlBak" system/controlDict
    trap - EXIT
    exit $rc
fi'
    fi
    if [ "$tool" = "pvbatch" ]; then
        extraPre='
if [ -z "${DISPLAY:-}" ]; then
    _ofUser="${WM_PROJECT_USER_DIR:-/fsx/of/user-v2412}"
    _ofLib="${_ofUser}/platforms/linux64GccDPInt32Opt/lib"
    _ofBin="${_ofUser}/platforms/linux64GccDPInt32Opt/bin"
    exec "${APPTAINER_BIN:-apptainer}" exec "${BIND_ARGS[@]}" --env "WM_PROJECT_USER_DIR=$_ofUser" --env "FOAM_USER_LIBBIN=$_ofLib" --env "FOAM_USER_APPBIN=$_ofBin" "$SIF" xvfb-run -a pvbatch "$@"
fi'
    fi
    cat > "$SHIM_DIR/.$tool.tmp" <<SHIM_EOF
#!/bin/bash
set -euo pipefail
SIF="\${OF_SIF_LOCAL:-/tmp/openfoam2412.sif}"
if [ ! -f "\$SIF" ]; then
    "\$(dirname "\$0")/ofStageSif"
fi
BIND_LIST=""
for p in /fsx /opt/amazon /opt/slurm /run/munge /dev/infiniband /dev/shm; do
    if [ -e "\$p" ]; then
        BIND_LIST="\${BIND_LIST:+\$BIND_LIST,}\$p"
    fi
done
if [ -n "\${OF_EXTRA_BINDS:-}" ]; then
    BIND_LIST="\${BIND_LIST:+\$BIND_LIST,}\$OF_EXTRA_BINDS"
fi
BIND_ARGS=()
if [ -n "\$BIND_LIST" ]; then
    BIND_ARGS=(--bind "\$BIND_LIST")
fi${extraPre}
_ofUser="\${WM_PROJECT_USER_DIR:-/fsx/of/user-v2412}"
_ofLib="\${_ofUser}/platforms/linux64GccDPInt32Opt/lib"
_ofBin="\${_ofUser}/platforms/linux64GccDPInt32Opt/bin"
exec "\${APPTAINER_BIN:-apptainer}" exec "\${BIND_ARGS[@]}" --env "WM_PROJECT_USER_DIR=\$_ofUser" --env "FOAM_USER_LIBBIN=\$_ofLib" --env "FOAM_USER_APPBIN=\$_ofBin" "\$SIF" "$cmd" "\$@"
SHIM_EOF
    chmod 0755 "$SHIM_DIR/.$tool.tmp"
    mv -f "$SHIM_DIR/.$tool.tmp" "$SHIM_DIR/$tool"
done

echo "wrote ${#TOOLS[@]} tool shims + ofPython + ofStageSif to $SHIM_DIR"
