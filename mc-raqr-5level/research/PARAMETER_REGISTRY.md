# PARAMETER_REGISTRY — MC-RAQR (Wang et al., IEEE JSAC 2026)

Nguồn duy nhất trong code là `python/mcraqr/params.py` (dict `REG`). Bảng dưới được sinh tự động từ `REG`. Lớp: **A** = có trong paper · **B** = suy ra · **C** = tài liệu khác / repo · **D** = giả định của nghiên cứu này.

**Quy ước 2π:** paper viết "Ωp = 10 MHz", "γ2 = 5.2 MHz" và trục Fig. 7/8 ghi "(Hz)". Code đọc mọi tốc độ X là X/2π = giá trị in (giống Harnessing và tài liệu Rydberg).
- Dạng đóng (10) đồng nhất bậc theo các tốc độ, nên ρ21 **không** phụ thuộc lựa chọn này.
- Đạo hàm dχ/dΩ (tức κ) và trục tần số của hàm truyền **có** phụ thuộc (OPEN_ISSUES M1).

| Tên | Giá trị (SI) | Đơn vị | Lớp | Nguồn | Ghi chú |
|---|---|---|---|---|---|
| `hbar` | 1.05457e-34 | J s | C | CODATA |  |
| `h` | 6.62607e-34 | J s | C | CODATA |  |
| `e` | 1.60218e-19 | C | C | CODATA | paper: q = elementary charge |
| `a0` | 5.29177e-11 | m | C | CODATA |  |
| `eps0` | 8.85419e-12 | F/m | C | CODATA |  |
| `c` | 2.99792e+08 | m/s | C | SI |  |
| `kB` | 1.38065e-23 | J/K | C | CODATA |  |
| `f34` | 6.945e+09 | Hz | A | Sec. V-A | 47D5/2-48P3/2 (AUX transition) |
| `mu34` | 1.57994e-26 | C m | A | Sec. V-A | Harnessing uses 1443.459 e a0 for the same pair of states; enters only via Omega_a (given directly) |
| `f45` | 3.74e+10 | Hz | A | Sec. V-A | 48P3/2-48S1/2 (MFC + signal transition) |
| `mu45` | 1.08119e-26 | C m | A | Sec. V-A |  |
| `L` | 0.1 | m | A | Sec. V-A | sensor (cell) length 10 cm |
| `N0` | 4.89e+16 | m^-3 | A | Sec. V-A | 4.89e10 cm^-3 |
| `lambda_p` | 8.52e-07 | m | C | Cs D2 line | /1>=6S1/2 -> /2>=6P3/2 (states given in Sec. V-A, wavelength not) |
| `lambda_c_laser` | 5.1e-07 | m | C | Cs 6P3/2-47D5/2 | not given; not used numerically |
| `mu12` | 3.81712e-29 | C m | C | repo configureRAQR.m | NOT given in MC-RAQR; repo value (Harnessing prints 2.5 e a0). Enters C -> alpha_p = kp L C |
| `gamma2` | 3.26726e+07 (= 2π·5.2e+06 Hz) | rad/s | A | Sec. V-A | decay of /2>; the only decay kept, eq. (9) |
| `d_beam` | 0.0017 | m | A | Sec. V-A | probe and coupling beam diameter |
| `P_probe` | 3.8e-06 | W | A | Sec. V-A |  |
| `P_coupling` | 0.017 | W | A | Sec. V-A |  |
| `Omega_p` | 6.28319e+07 (= 2π·1e+07 Hz) | rad/s | A | Sec. V-A | 'Omega_p = 10 MHz' read as 2pi x 10 MHz; checked vs 3.8 uW in VALIDATION |
| `Omega_c` | 3.16673e+07 (= 2π·5.04e+06 Hz) | rad/s | A | Sec. V-A | 'Omega_c = 5.04 MHz' |
| `Delta_p` | 0 | rad/s | A | Sec. II-B | probe resonant (assumption of eq. 10) |
| `G_LNA` | 1000 | - | A | Sec. V-A | 30 dB |
| `phi_0` | 0 | rad | A | Sec. V-A | input probe phase |
| `phi_l` | 0 | rad | A | Sec. V-A | local optical phase |
| `f_c` | 3.4e+09 | Hz | A | Sec. V-A | carrier; INCONSISTENT with f45 = 37.4 GHz (OPEN_ISSUES M2) |
| `N_sub` | 10 | - | A | Sec. V-B/C | number of subcarriers |
| `eta0` | 0.7 | - | A | Sec. V-D | antenna efficiency |
| `G_ANT` | 3.54813 | - | A | Sec. V-D | 5.5 dB |
| `G_REC` | 1 | - | A | Sec. V-D |  |
| `F_noise` | 3.98107 | - | A | Sec. V-D | 6 dB |
| `r_comm` | 1500 | m | A | Fig. 9 |  |
| `T` | 290 | K | D | assumption | temperature of ITN not given |
| `targets_fig10` | [(16.1, 300.1), (19.4, 330.2), (23.5, 370.3), (26.9, 400.4)] | (deg, m) | A | Fig. 10 |  |
| `targets_fig11` | [(16.1, 580.1), (19.4, 630.2), (23.5, 660.3), (26.9, 710.4)] | (deg, m) | A | Fig. 11 |  |
| `M_fig11` | 40 | - | A | Fig. 11 |  |
| `Delta_c` | 0 | rad/s | D | assumption | coupling detuning not given; 0 = standard EIT condition. Sensitivity in VALIDATION |
| `Delta_x` | 0 | rad/s | D | assumption | MFC/signal detuning from f45 not given; 0 (f_c = 3.4 GHz would give /Delta_x/ = 2pi x 34 GHz) |
| `Delta_s` | Delta_x | - | D | assumption | Delta_s in eq. (53) is undefined; read as Delta_x (tested) |
| `B_uniform` | 20 | - | D | Fig. 7 (B-panel) | comb lines; Fig.7 kappa(B)=4e9/sqrt(B) gives B~20 (uniform) and ~12 (non-uniform) |
| `B_nonuniform` | 12 | - | D | Fig. 7 (B-panel) | see B_uniform |
| `d_array/lambda_c` | 0.5 | - | D | assumption | ULA spacing d not given; half wavelength |
| `J_snap` | 10 | - | D | assumption | snapshots per subcarrier; Fig. 6 uses 10 symbols |
| `arc_mu12` | 2.68497e-29 | C m | C | ARC 3.10.2 | 6S1/2 m1/2 -> 6P3/2 m3/2 (sigma+), stretched chain consistent with mu34, mu45 of the paper |

| `arc_mu23` | 2.04504e-31 | C m | C | ARC 3.10.2 | 6P3/2 m3/2 -> 47D5/2 m5/2 (sigma+) |

| `arc_f34` | 6.94517e+09 | Hz | C | ARC 3.10.2 | 47D5/2 -> 48P3/2 |

| `arc_f45` | 3.73665e+10 | Hz | C | ARC 3.10.2 | 48P3/2 -> 48S1/2 (paper 37.4 GHz) |

| `arc_gamma2` | 3.2815e+07 (= 2π·5.22266e+06 Hz) | rad/s | C | ARC 3.10.2 | 6P3/2, 1/tau |

| `arc_gamma_ryd` | (24969.1 (= 2π·3973.96 Hz), 10945.5 (= 2π·1742.03 Hz), 18833.3 (= 2π·2997.42 Hz)) | rad/s | C | ARC 3.10.2 | 1/tau of 47D5/2, 48P3/2, 48S1/2 at T = 290 K (spont. + BBR); OMITTED by eq. (9) |

## Đại lượng suy ra (B)

| Đại lượng | Giá trị | Ghi chú |
|---|---|---|
| C = −2N0μ12²/(ε0ħΩp) | −2.43e-3 | cần μ12, paper không cho (dùng giá trị repo, lớp C) |
| kp·L·\|C\| | 1791 | L = 10 cm, nên hệ số hấp thụ rất lớn: P_out ∝ exp(−1791·Im ρ21) |
| Ωp từ 3.8 µW, 1.7 mm | 2π·2.89 MHz (đỉnh Gauss) | paper ghi 10 MHz (MISMATCH, VALIDATION M-R) |
| SNR mỗi sóng mang tại 0.5 MHz | 48.2 dB | đảo ngược từ Fig. 9 (8 Mbps tại 0.5 MHz); dùng làm điểm hiệu chỉnh duy nhất cho dự đoán dung lượng |
| B (số vạch comb) | 20 (uniform), 12 (non-uniform) | từ Fig. 7: κ(B) = 4e9/√B và κ_max ≈ 0.89e9 / 1.14e9 |

## Giả định lớp D cho κ và băng thông (mốc quét)

Paper không cho giá trị cố định của các tham số không quét trong Fig. 7/8, cũng không cho Δc, Δx. Mốc được chọn như sau (`run_figs.BASE`):

| Chế độ | Ωa/2π | Δa/2π | Ωy/2π | Δc, Δx | Lý do |
|---|---|---|---|---|---|
| large (Fig. 7) | 6 MHz | 20 MHz | 10 MHz | 0, 0 | đỉnh của từng panel Fig. 7 (Ωa ~6, Δa ~20) và vùng phẳng của Ωy |
| small (Fig. 8) | 1.8 MHz | 0.6 MHz | 2.2 MHz | 0, 0 | đỉnh Ωy ~2.2 và cuối trục Ωa. Δa = 0 cho κ(DC) ≈ 0 (điểm đối xứng) nên lấy 0.6 (giữa trục) |

**Độ nhạy:** trên 100 điểm làm việc (Ωa ∈ {2…12}, Δa ∈ {0.5…30}, Ωy ∈ {1…20} MHz):
- Dải phẳng ±3 dB của hệ 5 mức: trung vị 2.1 MHz, tối đa 10.3 MHz.
- Điểm −3 dB đầu tiên: trung vị 8.3 MHz, tối đa 17.9 MHz.
- Với hệ 4 mức, băng thông thay đổi 0.45–4.7 MHz khi Ω_LO đi từ 0.5 đến 10 MHz.

Các con số này cho thấy kết luận "băng thông của X" phụ thuộc mạnh vào điểm làm việc mà paper không công bố.

Các giả định khác:
- **Cảm biến:** d = λc/2; J = 10 snapshot; SNR −10/0/10 dB (Fig. 10) và 10 dB (Fig. 11); |α_k| = 1, pha ngẫu nhiên; s[n] là QPSK.
- **Fig. 5:** sóng mang ngẫu nhiên trong 50 MHz; lọc thông thấp lý tưởng tại 0.6 MHz (vạch đứt "3dB bandwidth" của Fig. 5b).
- **Dung lượng:** công suất nhiễu ∝ B_i = Bs/N (theo eq. 20–22), nên SNR_i ∝ 1/Bs.

## Đối chiếu ARC (lớp C, `arc_*` trong bảng trên)

Các giá trị `arc_*` được tính bằng ARC 3.10.2 và được `run_figs arc` kiểm lại trực tiếp (sai lệch < 1e-5). Chúng **không** thay thế giá trị lớp A trong kết quả chính; chỉ dùng cho biến thể "ARC" (VALIDATION M-A).

| Tham số | Paper / repo | ARC | Kết luận |
|---|---|---|---|
| μ34, μ45 | 1863.5, 1275.23 e a0 | 1863.53, 1275.25 | khớp: chuỗi stretched σ+ |
| μ12 | không cho; repo 4.5022 | 3.1669 (cùng chuỗi) | giá trị repo là phần tử rút gọn, không phải dipole của một cặp mức con |
| μ23 | không cho | 0.0241 | dùng để kiểm Ωc |
| f45 | 37.4 GHz | 37.3665 GHz | làm tròn |
| Phân rã \|3⟩, \|4⟩, \|5⟩ | bỏ qua | 2π·3974, 1742, 2997 Hz (290 K) | chỉ dùng trong biến thể |
| Bán kính chùm suy từ Ωp, Ωc | 1.7 mm (đường kính) | 0.173 / 0.175 mm | "1.7 mm" nhiều khả năng là 0.17 mm |

## Giá trị fit (hướng fit, 2026-12-11; KHÔNG thay bộ tham số chính)

Lưu tại `results/mcraqr/fit_params.npy`. Ký hiệu "D-fit".

| Tên | Giá trị fit | Mục tiêu | Ghi chú |
|---|---|---|---|
| `d_beam` (fit) | 0.348 mm | Ωp = 10, Ωc = 5.04 MHz | in 1.7 mm; sai 0.5 % cả hai |
| `Delta_c` (fit) | 2π·19.56 MHz | 6 đặc trưng Fig. 7/8 | thất bại ngoài mẫu (Fig. 6, 9) |
| `Delta_x` (fit) | 2π·22.89 MHz | như trên | như trên |
| `Omega_LO4` (fit) | không có | Fig. 9 thường 48 Mbps | không LO nào đạt |
