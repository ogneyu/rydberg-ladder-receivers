# PARAMETER_REGISTRY — shared-core

Lõi không chứa tham số vật lý của paper. Nó chỉ chứa hằng số. Tham số của từng paper nằm ở registry của branch tương ứng.

| Hằng số | `REPO_CONST` (giống repo gốc) | `CODATA` | Lớp | Ghi chú |
|---|---|---|---|---|
| ħ | 6.626e-34/(2π) J·s | 1.054571817e-34 | C | REPO_CONST dùng khi cần tái tạo bit-for-bit code gốc |
| e | 1.6e-19 C | 1.602176634e-19 | C | |
| a₀ | 5.2918e-11 m | 5.29177210903e-11 | C | |
| ε₀ | 8.85e-12 F/m | 8.8541878128e-12 | C | |
| c | 299792458 m/s | như bên trái | C | |
| k_B | 1.380649e-23 J/K | như bên trái | C | |
| h | — | 6.62607015e-34 | C | |

**Quy ước đơn vị:** mọi Ω, Δ, γ trong lõi đều là tần số **góc** (rad/s). Tham số paper cho ở dạng "X MHz" hay "Ω/2π = X MHz" được nhân 2π khi nhập vào lõi. Quy tắc này được ghi rõ trong registry của từng branch.
