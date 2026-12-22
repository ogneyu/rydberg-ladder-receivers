# PARAMETER_REGISTRY — Harnessing (Chen et al., IEEE TWC 2026)

Nguồn duy nhất trong code là `python/harnessing/params.py` (dict `REG`). Bảng dưới được sinh tự động từ `REG`.
Lớp: **A** = có trong paper · **B** = suy ra bằng công thức · **C** = tài liệu khác / hằng số chuẩn · **D** = giả định của nghiên cứu này.

**Quy ước 2π:** mọi Ω, Δ, γ trong code là tần số góc (rad/s). Paper viết "Ω/2π = X MHz" nên code nhập `2π·X·1e6`.
Tần số f_RF, B, Δf vẫn tính bằng Hz.

| Tên | Giá trị (SI) | Đơn vị | Lớp | Nguồn | Ghi chú |
|---|---|---|---|---|---|
| `e` | 1.6e-19 | C | A | Sec. IV-B | value printed in the paper |
| `a0` | 5.2e-11 | m | A | Sec. IV-B | paper prints 5.2e-11 (CODATA 5.29e-11) |
| `hbar` | 1.05457e-34 | J s | C | CODATA | not given in the paper |
| `h` | 6.62607e-34 | J s | C | CODATA |  |
| `kB` | 1.38065e-23 | J/K | C | CODATA |  |
| `eps0` | 8.854e-12 | F/m | A | Sec. IV-B |  |
| `Z0` | 377 | Ohm | A | Sec. IV-B |  |
| `c` | 2.99792e+08 | m/s | C | SI |  |
| `L` | 0.01 | m | A | Sec. IV-B | vapor-cell length |
| `N0` | 4.89e+16 | m^-3 | A | Sec. IV-B | 4.89e10 cm^-3 |
| `gamma2` | 3.26726e+07 (= 2π·5.2e+06 Hz) | rad/s | A | Sec. IV-B | gamma2/2pi = 5.2 MHz |
| `gamma3` | 24504.4 (= 2π·3900 Hz) | rad/s | A | Sec. IV-B | 47D5/2 inverse lifetime /2pi = 3.9 kHz |
| `gamma4` | 10681.4 (= 2π·1700 Hz) | rad/s | A | Sec. IV-B | 48P3/2 inverse lifetime /2pi = 1.7 kHz |
| `mu_RF` | 1.20096e-26 | C m | A | Sec. IV-B | /3>-/4> dipole (sign irrelevant) |
| `mu12` | 2.08e-29 | C m | A | Sec. IV-B | paper: 'p12 = (2.5 e a0)^2' -> interpreted as mu12 = 2.5 e a0 (p12 denotes mu^2 in eq. 3). Repo uses 4.5022 e a0. Enters alpha = kp L C0 Abar; see OPEN_ISSUES |
| `f_RF` | 6.9e+09 | Hz | A | Sec. IV-B |  |
| `lambda_p` | 8.52e-07 | m | A | Sec. IV-B |  |
| `lambda_c` | 5.1e-07 | m | A | Sec. IV-B |  |
| `P_in` | 2.07e-05 | W | A | Sec. IV-B | probe power |
| `d_probe` | 0.00076 | m | A | Sec. IV-B | 1/e^2 probe diameter |
| `Omega_p` | 5.02655e+07 (= 2π·8e+06 Hz) | rad/s | A | Sec. IV-B | Omega_p/2pi = 8 MHz |
| `Omega_c` | 6.28319e+06 (= 2π·1e+06 Hz) | rad/s | A | Sec. IV-B | Omega_c/2pi = 1 MHz |
| `Omega_RF_lofree` | 3.76991e+07 (= 2π·6e+06 Hz) | rad/s | A | Sec. IV-B | LO-free example |
| `Omega_RF_lod` | 125664 (= 2π·2e+04 Hz) | rad/s | A | Sec. IV-B | LO-dressed example |
| `Omega_LO` | 2.65779e+07 (= 2π·4.23e+06 Hz) | rad/s | A | Sec. IV-B | = Gamma/sqrt(3), checked in VALIDATION |
| `B` | 100000 | Hz | A | Sec. IV-B | bandwidth of the atomic system |
| `delta_f` | 15000 | Hz | A | Sec. IV-B | LO-RF beat frequency |
| `G_LNA` | 100 | - | A | Sec. IV-B | 20 dB |
| `R_L` | 50 | Ohm | A | Sec. IV-B |  |
| `D` | 0.55 | A/W | A | Sec. IV-B | PD responsivity |
| `T` | 290 | K | A | Sec. IV-B |  |
| `eta_eff` | 0.5 | - | A | Sec. IV-B | PD quantum efficiency |
| `P_Tx` | 1 | W | A | Sec. V-A | 30 dBm |
| `G_Tx` | 1.64059 | - | A | Sec. V-A | 2.15 dBi |
| `G_Rx_conv` | 1.64059 | - | A | Sec. V-A | conventional receiver |
| `h_abs2` | 1 | - | D | assumption | SNR-vs-distance plots are deterministic -> /h/^2 = 1 |
| `V_int` | 4.53646e-09 | m^3 | D | assumption | interaction volume = probe 1/e^2 cross-section x L |
| `N_atoms` | 2.21833e+08 | - | B | N0 * V_int | needed by Aeff (17) and E_SQL (40) |
| `theta_mode` | heterodyne | - | D | assumption | eq. (37) branch; superheterodyne / conventional superhet -> heterodyne |
| `use_hbar_in_theta` | True | - | A | eq. (37) | eq. (37) prints hbar*f (Callen-Welton uses h*f); literal choice kept, h variant in sensitivity |
| `TN_rydberg` | TIA | - | D | assumption | eq. (44): PD + TIA front-end -> 4 kB T B |
| `F_conv` | 1 | - | D | assumption | noise factor of conventional LNA not given -> 1 (0 dB) |
| `T2_rule` | 2/Gamma_FWHM | s | D | assumption | coherence time of eq. (40) not given; Lorentzian FWHM <-> T2 = 2/Gamma (angular) |
| `SQL_def` | ex+QPN | - | D | assumption | SQL curves: only extrinsic (BBR) and QPN noise kept, PSN and TN removed |
| `eps_THD` | 0.01 | - | D | assumption | THD tolerance of (56)-(58) not given; 1 % |
| `arc_mu12` | 2.19227e-29 | C m | C | ARC 3.10.2 | 6S1/2 m1/2 -> 6P3/2 m1/2 (pi) = 2.5857 e a0; repo 4.5022 ~ D2 reduced element (Steck convention 4.4786) |

| `arc_mu23` | 1.58408e-31 | C m | C | ARC 3.10.2 | 6P3/2 m1/2 -> 47D5/2 m1/2 (pi) |

| `arc_mu_RF` | 1.22383e-26 | C m | C | ARC 3.10.2 | 47D5/2 m1/2 -> 48P3/2 m1/2 (pi) |

| `arc_f_RF` | 6.94517e+09 | Hz | C | ARC 3.10.2 | 47D5/2 -> 48P3/2 (paper 6.9 GHz) |

| `arc_lambda_p` | 8.52347e-07 | m | C | ARC 3.10.2 |  |

| `arc_lambda_c` | 5.09714e-07 | m | C | ARC 3.10.2 |  |

| `arc_gamma2` | 3.2815e+07 (= 2π·5.22266e+06 Hz) | rad/s | C | ARC 3.10.2 | 6P3/2, 1/tau |

| `arc_gamma3` | 24969.1 (= 2π·3973.96 Hz) | rad/s | C | ARC 3.10.2 | 47D5/2 at T = 290 K (spont. + BBR) |

| `arc_gamma4` | 10945.5 (= 2π·1742.03 Hz) | rad/s | C | ARC 3.10.2 | 48P3/2 at T = 290 K (spont. + BBR) |

## Đại lượng suy ra (B), tính bởi `model.py`

| Đại lượng | Công thức | Giá trị |
|---|---|---|
| Γ (nửa độ rộng AT 4 mức) | Ωp√(2(Ωc²+Ωp²)/(2Ωp²+γ2²)) | 2π·7.326 MHz |
| Ā | γ2Ωp/(γ2²+2Ωp²) | 0.2683 |
| α = kp L C0 Ā | | 17.84 |
| Ω_LO,opt = Γ/√3 (eq. 79) | | 2π·4.229 MHz (paper ghi 4.23) |
| Γ_FWHM của EIT (số, có γ3, γ4) | quét Δc tại Ω_RF = 0 | 2π·5.64 MHz |
| A_eff Rydberg (eq. 17) | | 2.799e-4 m² |
| A_eff thường | G_Rx λ²/4π | |
| κ số tại Ω_LO,opt | dP_out/dΩ_RF | 3.756e-14 W/(rad/s) (giải tích 6.027e-14) |

## Phân tích độ nhạy (không dùng để ép khớp; chỉ để khoanh vùng nguyên nhân)

α ∝ μ12² N0 L. Ω_LO tối ưu được lấy bằng argmax e^{αΛ}|Λ′|. Tỉ số P_out(0.2 MHz)/P_out(8 MHz) là đại lượng đọc được từ Fig. 6(a), paper cho khoảng 2.5.

| Trường hợp | α | Ω_LO tối ưu /2π | P(0.2)/P(8) |
|---|---|---|---|
| Tham số paper (μ12 = 2.5 e a0, L = 1 cm) | 17.84 | 1.19 MHz | 1.6e4 |
| μ12 = 4.5022 e a0 (giá trị trong repo gốc) | 57.85 | 0.68 MHz | 4.5e13 |
| a0 lấy CODATA | 18.47 | 1.17 MHz | 2.3e4 |
| L = 1 mm *hoặc* N0/10 | 1.78 | 2.98 MHz | 2.64 |
| N0 × 2 | 35.68 | 0.86 MHz | 2.6e8 |
| α → 0 (giới hạn) | 0 | Γ/√3 = 4.23 MHz | 1 |

Kết luận:
- Fig. 6(a) chỉ nhất quán khi α ≈ 1.7, tức tích N0·L·μ12² nhỏ hơn khoảng 10 lần so với giá trị in trong paper.
- Không có α nào cho Ω_LO tối ưu bằng 4.67 MHz, vì giá trị này vượt cận Γ/√3.

Các tham số trên **không** được đổi trong kết quả chính. Xem OPEN_ISSUES H3.

Các giả định lớp D khác:
- `use_hbar_in_theta`: thay ħ bằng h trong eq. (37) làm NEF tăng 2π lần, tức σ²_ex tăng khoảng 8 dB.
- `T2_rule`: E_SQL ∝ 1/√T2.
- `F_conv`: SNR thường giảm đúng bằng F (dB).

Không giả định nào trong số này đủ để giải thích các chênh lệch 27–56 dB ghi trong VALIDATION.

## Đối chiếu ARC (lớp C, `arc_*` trong bảng trên)

Các giá trị `arc_*` được tính bằng ARC 3.10.2 và được `run_figs arc` kiểm lại trực tiếp. Chúng không thay giá trị lớp A trong kết quả chính; chỉ dùng cho biến thể "ARC" (VALIDATION mục 9).

| Tham số | Paper | ARC | Kết luận |
|---|---|---|---|
| μ12 | 2.5 e a0 (cách đọc của H2) | 2.5857 (π) | xác nhận cách đọc; giá trị repo 4.5022 không dùng được cho Ω |
| μ_RF | 1443.459 e a0 | 1443.48 (π) | khớp |
| γ3, γ4 | 3.9, 1.7 kHz | 3.974, 1.742 kHz (290 K) | khớp |
| Ωp từ công suất | 8 MHz | 8.68 MHz | khớp trong 8 % |
| C6(47D5/2) | — | −1.21 / +0.34 GHz µm⁶ | r_b = 3.9–4.8 µm (paper 13 µm) |

Không bộ tham số ARC nào đưa α về ≈ 1.7. Bảng độ nhạy ở trên vẫn đúng.

## Giá trị fit (hướng fit, 2026-12-11; KHÔNG thay bộ tham số chính)

Ký hiệu "D-fit": giá trị suy ra bằng cách fit vào hình của paper, chỉ dùng cho phép so sánh ở ladder-6level. Lưu tại `results/harnessing/fit_params.npy`.

| Tên | Giá trị fit | Mục tiêu | Ghi chú |
|---|---|---|---|
| `od_scale` | 0.188 | Fig. 6(a), P_out tại 0.2 và 8 MHz | nhân vào N0·L (α 17.84 → 3.36). Fit kém: lệch 2× ở 0.2 MHz |
| `noise_choice` | heterodyne, ħ, T2 = 2/Γ, F_conv = 1 | lợi thế LO-dressed +35…40 dB | tổ hợp gần nhất trong 24 (−55.7 dB); không đạt mục tiêu. Trùng với lựa chọn mặc định |
