#!/bin/bash
# ==============================================================================
# Script tu dong nhan kien truc GPU NVIDIA, bien dich va chay histogram_diff_cuda.cu
# de tinh Hinh 3.2: H_{L1 (Gaston-S / STCPM)} - H_{L2 (Gaston TCPM)}
# tren cac server thue GPU Linux (Vast.ai, RunPod, Lambda, 1x..8x GPU).
#
# Cach dung:
#   chmod +x run_gpu_server.sh
#   ./run_gpu_server.sh [w_start] [w_end] [gaston_s_option] [max_wo]
#
# Cac lua chon gaston_s_option (chon bo tham so STCPM L1 de so sanh voi Gaston L2):
#   3 = Bo 3 (Gaston-S, n8=140)               vs Gaston (TCPM goc) [mac dinh]
#   1 = Bo 1 (STCPM moi n8=137)               vs Gaston (TCPM goc)
#   2 = Bo 2 (STCPM moi n8=138)               vs Gaston (TCPM goc)
#   0 = Chay CA 3 BO STCPM (Bo 1, Bo 2, Bo 3) vs Gaston (TCPM goc)
#
# Vi du:
#   ./run_gpu_server.sh              # Mac dinh: Gaston-S vs Gaston, w_in=1..6
#   ./run_gpu_server.sh 1 7 3        # Gaston-S chuan vs Gaston, w_in=1..7
#   ./run_gpu_server.sh 1 7 1        # Bo 1 (n8=137) vs Gaston, w_in=1..7
#   ./run_gpu_server.sh 1 7 2        # Bo 2 (n8=138) vs Gaston, w_in=1..7
#   ./run_gpu_server.sh 1 7 0        # Ca 3 bo STCPM vs Gaston, w_in=1..7
# ==============================================================================

set -e

SRC="histogram_diff_cuda.cu"
BIN="histogram_diff_cuda"

if [ ! -f "$SRC" ]; then
    echo "[LOI] Khong tim thay file $SRC trong thu muc hien tai."
    exit 1
fi

if ! command -v nvcc >/dev/null 2>&1; then
    echo "[LOI] Khong tim thay nvcc. Hay cai CUDA Toolkit hoac them /usr/local/cuda/bin vao PATH."
    exit 1
fi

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

echo "[+] Dang bien dich $SRC..."
if ! nvcc -O3 -Xcompiler -fopenmp $ARCH_FLAG "$SRC" -o "$BIN"; then
    echo "[!] Khong bat duoc OpenMP, thu bien dich lai che do 1 GPU..."
    nvcc -O3 $ARCH_FLAG "$SRC" -o "$BIN"
fi

echo "[+] Bien dich thanh cong! Bat dau chay ./$BIN $*"
./"$BIN" "$@"
