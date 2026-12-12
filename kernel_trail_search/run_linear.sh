#!/bin/bash
# ==============================================================================
# Script tim vet TUYEN TINH 3 vong cho cac bo tham so STCPM / Gaston-S
# Doc tung khoi trang thai kernel trong kernel_states/<preset>/Sbox_*.txt,
# ep cung mat na tuyen tinh stateend[0] va statestart[1] (dao chi so cot 63-i),
# roi goi MiniZinc (Chuffed) giai song song.
# ==============================================================================

set -e

MAX_JOBS=12

function wait_for_slot {
    while [ "$(jobs -r | wc -l)" -ge "$MAX_JOBS" ]; do
        sleep 1
    done
}

results_dir="$1"
sboxnum="$2"
preset="${3:-gaston_s}"
nr=3

run_dir="./${results_dir}/linear/rounds${nr}_sbox${sboxnum}"
log_dir="${run_dir}/logs"
kernel_file="kernel_states/${preset}/Sbox_${sboxnum}.txt"

mkdir -p "$log_dir"

echo "[TUYEN TINH] Bat dau doc file trang thai kernel: ${kernel_file}"
echo "[TUYEN TINH] So vong: ${nr} | So tien trinh song song toi da: ${MAX_JOBS}"

num=0
take=0

while IFS= read -r p || [ -n "$p" ]; do
    p=${p//$'\r'/}
    if [ -z "$p" ]; then
        continue
    fi

    if [[ "$p" == *"-"* ]]; then
        mzn_file="${run_dir}/model_${num}.mzn"
        cp "./${results_dir}/linear.mzn" "$mzn_file"
        take=1
        continue
    fi

    if [ "$take" -ge 1 ] && [ "$take" -le 5 ]; then
        row=$((take - 1))
        for ((i = 0; i < ${#p}; i++)); do
            bit=${p:$i:1}
            if [ "$bit" = "1" ] || [ "$bit" = "0" ]; then
                echo "constraint stateend[0,${row},63-${i}] = ${bit};" >> "$mzn_file"
            fi
        done
        take=$((take + 1))
        continue
    fi

    if [ "$take" -ge 6 ] && [ "$take" -le 10 ]; then
        row=$((take - 6))
        for ((i = 0; i < ${#p}; i++)); do
            bit=${p:$i:1}
            if [ "$bit" = "1" ] || [ "$bit" = "0" ]; then
                echo "constraint statestart[1,${row},63-${i}] = ${bit};" >> "$mzn_file"
            fi
        done

        if [ "$take" -lt 10 ]; then
            take=$((take + 1))
            continue
        fi

        take=0
        wait_for_slot
        echo "[TUYEN TINH] Dang giai khoi kernel so ${num} -> ${log_dir}/result_${num}.txt"
        minizinc --solver "chuffed" -a -D "nr = ${nr};" --time-limit 7200000 --output-time --statistics \
            "$mzn_file" > "${log_dir}/result_${num}.txt" &
        num=$((num + 1))
    fi
done < "$kernel_file"

echo "[TUYEN TINH] Da gui ${num} khoi cho MiniZinc, dang cho tat ca tien trinh hoan tat..."
wait
echo "[TUYEN TINH] Hoan tat giai ${num} khoi trang thai kernel (${sboxnum} bit)!"
