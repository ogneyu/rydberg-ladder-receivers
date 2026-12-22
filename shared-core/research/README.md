# shared-core — lõi N mức dùng chung

Branch `shared-core` (worktree `shared-core`).
Repo gốc `D:/RydbergComms` (branch `main`) **không bị sửa**. Ở branch này chỉ **thêm** file, không file gốc nào bị sửa.

## Cấu trúc thư mục

```
D:/RydbergComms                 original/  (main, không sửa)
shared-core       branch shared-core
harnessing-4level branch harnessing-4level
mc-raqr-5level    branch mc-raqr-5level
```

Cách chia sẻ code (không commit, không cơ chế đồng bộ): hai branch nghiên cứu import trực tiếp file
`shared-core/python/utils/nlevel.py` qua đường dẫn tương đối `../shared-core`
(có thể đổi bằng biến môi trường `RYDBERG_SHARED_CORE`). Sửa lõi ở **một chỗ duy nhất** là shared-core.

## File thêm mới

| File | Nội dung |
|---|---|
| `python/utils/nlevel.py` | Hamiltonian bậc thang N mức, Liouvillian (Lindblad), steady state, kiểm tra ma trận mật độ, đáp ứng tuyến tính (hàm truyền), RK4 miền thời gian, đọc quang (χ, truyền qua), mô hình 4 mức của repo viết lại bằng lõi tổng quát |
| `python/utils/arc_cs.py` | dữ liệu Cs từ ARC (tuỳ chọn, `pip install arc-alkali-rydberg-calculator`): tần số, dipole theo mức con, tốc độ phân rã ở nhiệt độ T, Rabi từ công suất, chuyển tiếp lân cận theo phân cực, C6 / bán kính blockade |
| `python/utils/tests/test_nlevel_core.py` | 11 test kiểm chứng (xem VALIDATION.md) |
| `research/*.md` | Tài liệu |

Không viết lại MATLAB: máy không có MATLAB nên không thể chạy để kiểm chứng. Thay vào đó, test T1 chứa bản port nguyên văn
`getSteadySolution.m` sang Python làm chuẩn đối chiếu.

## Chạy

```bash
cd shared-core/python
python -m utils.tests.test_nlevel_core      # ~1 phút (T9 tích phân RK4 600 µs)
```

## Giải thích vật lý / code

**1. Mô phỏng gì?** Nguyên tử Cs trong cell hơi, kích thích bậc thang |1⟩→|2⟩ (probe 852 nm) →|3⟩ (coupling 510 nm)
→|4⟩→|5⟩… (trường RF/vi sóng). Đại lượng đo là ρ₂₁, vì nó quyết định độ cảm χ và độ truyền qua của probe.

**2. Công thức.** Phương trình chủ Lindblad
`dρ/dt = −i[H,ρ] + Σ_C (CρC† − ½{C†C,ρ})`, với H/ħ tính bằng rad/s trong hệ quay (RWA):
- `H[k+1,k] = Ω_k/2`, `H[k,k+1] = Ω_k*/2`;
- đường chéo là năng lượng hệ quay, ví dụ repo dùng `0, −Δp, −(Δp+Δc), −(Δp+Δc+Δl)`.

Vector hóa theo cột (giống MATLAB): `vec(AXB) = (Bᵀ⊗A) vec X`, suy ra
`L = −i(I⊗H − Hᵀ⊗I) + Σ [C*⊗C − ½(I⊗C†C + (C†C)ᵀ⊗I)]`.

**3. Tham số.**
- Ω: tần số Rabi (rad/s).
- Δ: detuning (rad/s).
- Toán tử phân rã `decay_op(N, from, to, γ) = √γ|to⟩⟨from|`.
- Transit γ: `√γ|1⟩⟨j|` với mọi j, tương đương `dρ/dt = γ(|1⟩⟨1| − ρ)`, khớp `transient_quantum.py`.

**4. Code thực hiện.**
- `liouvillian()` dựng L theo công thức trên.
- `steady_state()` thay hàng `dρ₁₁/dt` (phụ thuộc tuyến tính, vì Tr bảo toàn) bằng điều kiện `Tr ρ = 1`, rồi giải hệ tuyến tính chính xác. Hàm cũng tính tỉ số kỳ dị thứ hai của L để phát hiện steady state không duy nhất (mức bị cô lập, không phân rã).
- `linear_response()`: với `H = H0 + εV e^{iωt}`, nghiệm bậc 1 là `X(ω) = (iω − L0)⁻¹ vec(−i[V,ρ0])`. Đây là hàm truyền, tương đương `getPerturbationTransferFunctions.m` nhưng tính số trực tiếp tại từng tần số, không cần đa thức symbolic.
- `am_gain()`: hệ số khuếch đại phức của Im/Re ρ_mn khi điều biên thực `a·cos(ωt)` lên một chuyển mức. Đây là đại lượng dùng để tính băng thông 3 dB.

**5. Đầu ra.** ρ (ma trận N×N), `SteadyStateInfo` (residual, suy biến), hàm truyền phức theo ω.

**6. Kiểm tra đúng sai.** Chạy test (VALIDATION.md):
- Hermitian, trace = 1, trị riêng ≥ 0;
- so với solver gốc;
- so với nghiệm giải tích 2 mức và EIT probe yếu;
- giới hạn 5→4 mức;
- DC gain so với sai phân hữu hạn;
- hàm truyền so với RK4 miền thời gian.
