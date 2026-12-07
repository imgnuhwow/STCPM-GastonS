#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>

#define GASTONS_NROWS 5

// Tham số bộ trộn STCPM trong hoán vị Gaston-S
#define GASTONS_r 1
#define GASTONS_s 36
#define GASTONS_u 26
#define GASTONS_t0 6
#define GASTONS_t1 10
#define GASTONS_t2 27
#define GASTONS_t3 41
#define GASTONS_t4 50

typedef struct {
  uint64_t x[GASTONS_NROWS];
} gaston_s_state_t;

// Hàm dịch vòng trái 64-bit an toàn
static inline uint64_t rotate_left64(uint64_t x, unsigned int n) {
  n &= 63U;
  if (n == 0U) {
    return x;
  }
  return (x << n) | (x >> (64U - n));
}

// In một từ 64-bit dạng nhị phân theo từng nhóm 8 bit
static void print_word_binary(uint64_t val) {
  for (int b = 63; b >= 0; b--) {
    printf("%d", (int)((val >> b) & 1ULL));
    if (b % 8 == 0 && b != 0) {
      printf(" ");
    }
  }
  printf("\n");
}

// In trạng thái dưới dạng thập lục phân (Hexadecimal)
void print_state_hex(const gaston_s_state_t *st) {
  printf("Trạng thái dạng thập lục phân (Hex):\n");
  for (int row = 0; row < GASTONS_NROWS; row++) {
    printf("  x[%d] = 0x%016" PRIX64 "\n", row, st->x[row]);
  }
}

// In trạng thái dưới dạng nhị phân (Binary)
void print_state_binary(const gaston_s_state_t *st) {
  printf("Trạng thái dạng nhị phân (Binary):\n");
  for (int row = 0; row < GASTONS_NROWS; row++) {
    printf("  x[%d]: ", row);
    print_word_binary(st->x[row]);
  }
}

// Cài đặt bộ trộn STCPM (Symmetric Twin Column Parity Mixer)
void theta_stcpm(gaston_s_state_t *A) {
  static const unsigned int t[GASTONS_NROWS] = {
      GASTONS_t0, GASTONS_t1, GASTONS_t2, GASTONS_t3, GASTONS_t4};

  // 1. Tính chẵn lẻ cột P và vectơ hiệu ứng E = P + (P <<< r)
  uint64_t P = A->x[0] ^ A->x[1] ^ A->x[2] ^ A->x[3] ^ A->x[4];
  uint64_t E = P ^ rotate_left64(P, GASTONS_r);

  // 2. Tính chẵn lẻ dịch vòng Q và vectơ hiệu ứng F = Q + (Q <<< s)
  uint64_t Q =
      rotate_left64(A->x[0], GASTONS_t0) ^ rotate_left64(A->x[1], GASTONS_t1) ^
      rotate_left64(A->x[2], GASTONS_t2) ^ rotate_left64(A->x[3], GASTONS_t3) ^
      rotate_left64(A->x[4], GASTONS_t4);
  uint64_t F = Q ^ rotate_left64(Q, GASTONS_s);

  printf("\n--- Kết quả sau từng bước biến đổi trung gian ---\n");
  printf("P = 0x%016" PRIX64 " | ", P);
  print_word_binary(P);
  printf("E = 0x%016" PRIX64 " | ", E);
  print_word_binary(E);
  printf("Q = 0x%016" PRIX64 " | ", Q);
  print_word_binary(Q);
  printf("F = 0x%016" PRIX64 " | ", F);
  print_word_binary(F);

  // 3. Trộn vào từng hàng theo công thức: A_i <- A_i + ((E + (F <<< t_i)) <<<
  // u)
  for (int i = 0; i < GASTONS_NROWS; i++) {
    uint64_t term_i = rotate_left64(E ^ rotate_left64(F, t[i]), GASTONS_u);
    printf("Trộn hàng %d = 0x%016" PRIX64 " | ", i, term_i);
    print_word_binary(term_i);
    A->x[i] ^= term_i;
  }
}

int main(void) {
  gaston_s_state_t state = {{0}};

  // Khởi tạo giá trị ban đầu cho trạng thái (2 bit hoạt động tại hàng 1 và hàng
  // 3)
  state.x[0] = 0x0000000000000000ULL;
  state.x[1] = 0x8000000000000000ULL;
  state.x[2] = 0x0000000000000000ULL;
  state.x[3] = 0x8000000000000000ULL;
  state.x[4] = 0x0000000000000000ULL;

  printf("=== Trạng thái ban đầu ===\n");
  print_state_hex(&state);
  print_state_binary(&state);

  theta_stcpm(&state);

  printf("\n=== Trạng thái sau khi qua bộ trộn STCPM ===\n");
  print_state_hex(&state);
  print_state_binary(&state);

  return 0;
}
