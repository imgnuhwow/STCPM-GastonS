#!/bin/bash
# ==============================================================================
# Script tu dong nhan kien truc GPU NVIDIA, bien dich va chay histogram_2d_cuda.cu
# tren cac server thue GPU Linux (Vast.ai, RunPod, Lambda, Oracle, 1x..8x GPU).
#
# Cach dung:
#   chmod +x run_gpu_server.sh
#   ./run_gpu_server.sh [w_start] [w_end] [param_id] [max_wo]
#
# Vi du:
#   ./run_gpu_server.sh             # Mac dinh: Gaston-S, w_in=1..7, w_out<=23
#   ./run_gpu_server.sh 1 8         # Gaston-S, w_in=1..8
#   ./run_gpu_server.sh 1 9 3 23    # Gaston-S, w_in=1..9 (tren cum 4x/8x GPU)
#   ./run_gpu_server.sh 1 7 1       # Bo tham so 1 (n8=137), w_in=1..7
# ==============================================================================

set -e

SRC="histogram_2d_cuda.cu"
BIN="histogram_2d_cuda"

if [ ! -f "$SRC" ]; then
    echo "[LOI] Khong tim thay file $SRC trong thu muc hien tai."
    exit 1
fi

if ! command -v nvcc >/dev/null 2>&1; then
    echo "[LOI] Khong tim thay nvcc. Hay cai CUDA Toolkit hoac them /usr/local/cuda/bin vao PATH."
    exit 1
fi

# Tu dong lay Compute Capability tu nvidia-smi (vd: 7.5 -> sm_75, 8.0 -> sm_80, 12.0 -> sm_120)
ARCH_FLAG=""
if command -v nvidia-smi >/dev/null 2>&1; then
    CC=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -n 1 | tr -d '[:space:]')
    if [ -n "$CC" ]; then
        SM_NUM=$(echo "$CC" | tr -d '.')
        ARCH_FLAG="-arch=sm_${SM_NUM}"
        GPU_CNT=$(nvidia-smi --query-gpu=name --format=csv,noheader | wc -l)
        GPU_NAME=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -n 1)
        echo "[+] Phat hien ${GPU_CNT}x GPU: ${GPU_NAME} (Compute Capability ${CC} -> ${ARCH_FLAG})"
    fi
fi

# Bien dich voi OpenMP (tu dong fallback neu moi truong khong ho tro -fopenmp)
echo "[+] Dang bien dich $SRC..."
if ! nvcc -O3 -Xcompiler -fopenmp $ARCH_FLAG "$SRC" -o "$BIN"; then
    echo "[!] Khong bat duoc OpenMP, thu bien dich lai che do 1 GPU..."
    nvcc -O3 $ARCH_FLAG "$SRC" -o "$BIN"
fi

echo "[+] Bien dich thanh cong! Bat dau chay ./$BIN $*"
./"$BIN" "$@"
