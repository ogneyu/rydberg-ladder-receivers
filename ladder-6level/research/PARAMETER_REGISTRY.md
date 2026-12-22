# PARAMETER_REGISTRY — ladder-6level (nghiên cứu thiết kế 6 mức)

Nguồn duy nhất trong code là `python/ladder6/params.py` (dict `REG`). Bảng dưới được sinh tự động từ `REG`.
Lớp: **A** = in trong một trong hai paper (MC-RAQR, Harnessing) · **B** = suy ra bằng công thức · **C** = ARC 3.10.2 / CODATA · **D** = giả định của nghiên cứu này.
Mọi Ω, Δ, γ là tần số góc (rad/s); "2π·X Hz" nghĩa là X Hz. Các giá trị ARC được `design levels` tính lại trực tiếp và đối chiếu (sai lệch < 1e-4).

**Nguyên tắc:** một bộ tham số vật lý **duy nhất** cho mọi kiến trúc (4L, 5L, 6La, 6Lb, 5Lc, 6Lc). Không tham số nào được chọn để làm một kiến trúc thắng. Các điều khiển vi ba (Ω, Δ của từng trường) **không** phải tham số cố định: mỗi kiến trúc được tối ưu riêng trong cùng ràng buộc.

| Tên | Giá trị (SI) | Đơn vị | Lớp | Nguồn | Ghi chú |
|---|---|---|---|---|---|
| `hbar` | 1.05457e-34 | J s | C | CODATA |  |
| `eps0` | 8.85419e-12 | F/m | C | CODATA |  |
| `c` | 2.99792e+08 | m/s | C | SI |  |
| `L` | 0.1 | m | A | MC-RAQR Sec. V-A | cell length 10 cm (paper-like variant) |
| `L_phys` | 0.01 | m | A | Harnessing Sec. IV-B | cell length 1 cm for the physical (transit) variant: with transit the Doppler-free 10-cm cell transmits only 3e-13 of the probe field (MC-RAQR baseline), the 1-cm cell 5.6 % |
| `N0` | 4.89e+16 | m^-3 | A | MC-RAQR / H | 4.89e10 cm^-3 (both papers) |
| `Omega_p` | 6.28319e+07 (= 2π·1e+07 Hz) | rad/s | A | MC-RAQR Sec. V-A |  |
| `Omega_c` | 3.16673e+07 (= 2π·5.04e+06 Hz) | rad/s | A | MC-RAQR Sec. V-A |  |
| `lambda_p` | 8.52347e-07 | m | C | ARC 3.10.2 |  |
| `mu12` | 2.68497e-29 | C m | C | ARC 3.10.2 | 6S1/2 m1/2 -> 6P3/2 m3/2 |
| `mu34` | 1.57996e-26 | C m | C | ARC 3.10.2 | 47D5/2 m5/2 - 48P3/2 m3/2 (= MC-RAQR 1863.5) |
| `mu45` | 1.0812e-26 | C m | C | ARC 3.10.2 | 48P3/2 m3/2 - 48S1/2 m1/2 (= MC-RAQR 1275.23) |
| `mu56` | 9.1668e-27 | C m | C | ARC 3.10.2 | 48S1/2 m1/2 - 48P1/2 m-1/2 (sigma-), chosen |6>, see design.levels |
| `f34` | 6.94517e+09 | Hz | C | ARC 3.10.2 |  |
| `f45` | 3.73665e+10 | Hz | C | ARC 3.10.2 |  |
| `f56` | 3.4926e+10 | Hz | C | ARC 3.10.2 |  |
| `gamma2` | 3.2815e+07 (= 2π·5.22266e+06 Hz) | rad/s | C | ARC 3.10.2 | 6P3/2 |
| `gamma_ryd` | (24969.1 (= 2π·3973.96 Hz), 10945.5 (= 2π·1742.03 Hz), 18833.3 (= 2π·2997.42 Hz), 10606 (= 2π·1688 Hz)) | rad/s | C | ARC 3.10.2 | 1/tau of 47D5/2, 48P3/2, 48S1/2, 48P1/2 at 290 K; decay to |1> (channel changes amplitudes <= 12 %, mc-raqr-5level VALIDATION M-A) |
| `Delta_p` | 0 | rad/s | D | assumption | resonant probe (both papers) |
| `Delta_c` | 0 | rad/s | D | assumption | resonant coupling (EIT condition) |
| `OMEGA_MW_MAX` | 2.51327e+08 (= 2π·4e+07 Hz) | rad/s | D | assumption | upper bound of every microwave Rabi frequency (LO / AUX / dressing); Fig. 7 axes of MC-RAQR end at ~40 MHz |
| `DELTA_MW_MAX` | 1.88496e+08 (= 2π·3e+07 Hz) | rad/s | D | assumption | upper bound of every microwave detuning (Fig. 7 Delta_a axis) |
| `readout` | BCOD opt phase | - | D | assumption | balanced coherent optical detection with phase-locked local optical field (MC-RAQR (13)-(14)); probe field n = 1 + chi/2; intensity read-out reported as a variant |
| `kB` | 1.38065e-23 | J/K | C | CODATA |  |
| `m_Cs` | 2.20695e-25 | kg | C | CODATA / NIST |  |
| `T` | 290 | K | D | assumption | cell temperature (MC-RAQR noise temperature 290 K; not stated for the cell) |
| `w_beam` | 0.00017 | m | D | ARC check (mc-raqr-5level M5) | 1/e^2 radius that reproduces BOTH printed Omega_p (3.8 uW) and Omega_c (17 mW); paper prints '1.7 mm' |
| `v_mean` | 214.939 | m/s | B | sqrt(8 kB T/(pi m)) |  |
| `gamma_transit` | 1.07384e+06 (= 2π·170906 Hz) | rad/s | B | repo configureRAQR.m (Transit) | v_mean/(w sqrt(2 ln2)); NOT in either paper; 0 = paper-like variant |
| `P_probe` | 3.8e-06 | W | A | MC-RAQR Sec. V-A |  |
| `photon_flux` | 1.63051e+13 | 1/s | B | P_probe/(h nu) |  |
| `E_sig` | (0.001, 1e-05) | V/m | D | assumption | signal field amplitudes for the capacity figure of merit |
| `SNR_rule` | 4 Phi |kappa_E(f)|^2 E^2 / B | - | D | assumption | coherent (BCOD) detection limited by probe/LO shot noise, unit efficiency, flat signal PSD over [0, B], ideal equalisation (water-filling not used) |
| `eta_pd` | 0.8 | - | D | repo configureRAQR.m (eta) | photodiode quantum efficiency; shot noise x 1/eta |
| `P_LO_opt` | 0.001 | W | D | assumption | optical LO power of the balanced detector (sets LO shot noise vs electronics) |
| `CMRR_dB` | 25 | dB | D | assumption | common-mode rejection of the balanced detector (LO intensity noise) |
| `RIN_dB` | -140 | dB/Hz | D | repo sim_noise.m | one-sided relative intensity noise of probe, coupling and optical LO lasers |
| `TIA_in` | 1.8e-12 | A/sqrt(Hz) | D | repo sim_noise.m (DHPCA-100) | TIA input current noise, one-sided |
| `TIA_vn` | 2.8e-09 | V/sqrt(Hz) | D | repo sim_noise.m (DHPCA-100) | TIA input voltage noise, one-sided |
| `PD_Rs` | 1000 | Ohm | D | repo sim_noise.m | photodiode bias resistor (Johnson noise 4kT/Rs) |
| `TIA_Zin` | 60 | Ohm | D | repo sim_noise.m |  |
| `linewidth` | 10000 | Hz | D | assumption | Lorentzian (white-FM) linewidth of probe and coupling lasers, independent; S_Delta = 4 pi dnu (rad/s)^2/Hz; swept 0.1-100 kHz |
| `dL_path` | 0.1 | m | D | assumption | probe / optical-LO path mismatch of the BCOD (residual laser phase noise) |
| `L_MW_dBc` | -140 | dBc/Hz | D | assumption | AM and PM noise of every microwave source (LO, AUX, dressing) at MHz offsets; relative PSD 2 x 10^(L/10) |
| `T_BBR` | 290 | K | D | assumption | isotropic thermal field at the cell (Rayleigh-Jeans, one spherical component = 1/3) |

## Chuỗi mức và lý do chọn

| Mức | Trạng thái (m) | Bước tới mức sau | Tần số | Dipole (e a0) | Phân rã 290 K (/2π) |
|---|---|---|---|---|---|
| \|1⟩ | 6S1/2 (1/2) | probe σ+ | 852.35 nm | 3.1669 | — |
| \|2⟩ | 6P3/2 (3/2) | coupling σ+ | 509.71 nm | 0.0241 | 5.2227 MHz |
| \|3⟩ | 47D5/2 (5/2) | xuống, σ+ | 6.94517 GHz | 1863.53 | 3974 Hz |
| \|4⟩ | 48P3/2 (3/2) | xuống, σ+ | 37.3665 GHz | 1275.25 | 1742 Hz |
| \|5⟩ | 48S1/2 (1/2) | lên, **σ−** | 34.926 GHz | 1081.2 | 2997 Hz |
| \|6⟩ | 48P1/2 (−1/2) | — | — | — | 1688 Hz |

Mức 1–5 đúng như MC-RAQR. ARC cho thấy μ34 và μ45 của paper là dipole của chuỗi stretched này (mc-raqr-5level M-A).

Mức 6 được chọn bằng `design levels`. Ứng viên là mọi trạng thái nối lưỡng cực với 48S1/2 m1/2 có dipole ≥ 100 e a0. Tiêu chí là dipole × min(khoảng cách tới chuyển tiếp xuyên nhiễu gần nhất, 2 GHz):

| Ứng viên | Tần số | Dipole | Xuyên nhiễu gần nhất | Ghi chú |
|---|---|---|---|---|
| **48P1/2 m−1/2 (σ−)** | 34.926 GHz | 1081 | 1.76 GHz | **chọn** |
| 48P1/2 m+1/2 (π) | 34.926 GHz | 765 | 1.76 GHz | dipole yếu hơn |
| 47P3/2 (3 cách phân cực) | 40.208 GHz | 688–1191 | 0.19–0.49 GHz | gần 47S1/2, 46D |
| 47P1/2 | 42.820 GHz | 657–929 | 0.04–0.24 GHz | |
| 49P, 46P | 108–126 GHz | 118–161 | | dipole yếu khoảng 8 lần |

## Các biến thể vật lý

| Biến thể | Transit | Cell | Lý do |
|---|---|---|---|
| **transit** (chính) | 2π·171 kHz (mô hình repo, w = 0.17 mm, 290 K) | L = 1 cm (Harnessing, lớp A) | gần thực tế hơn; cell 10 cm mờ đục khi có transit (OPEN_ISSUES L2) |
| **notransit** (giống paper) | 0 | L = 10 cm (MC-RAQR, lớp A) | như hai paper (chỉ phân rã tự nhiên) |

## Ràng buộc và thước đo (lớp D)

| Đại lượng | Giá trị | Lý do |
|---|---|---|
| Rabi vi ba mỗi trường | ≤ 2π·40 MHz; lấy mẫu từ 0.1 MHz, tối ưu cho phép xuống 100 Hz (tắt) | trục Fig. 7 MC-RAQR |
| Lệch tần vi ba | \|Δ\| ≤ 2π·30 MHz | trục Δa Fig. 7 |
| Δp, Δc | 0 | EIT cộng hưởng (cả hai paper) |
| Đọc tín hiệu | BCOD, pha LO quang tối ưu; n = 1 + χ/2 | MC-RAQR (13)–(14) |
| κ_E | \|δE_probe/E_probe\| trên mỗi V/m trường tín hiệu (m/V) | thước đo theo trường, không phụ thuộc băng tần |
| Dung lượng | C(B) = ∫₀ᴮ log₂(1 + 4Φ\|κ_E(f)\|²E²/B) df, Φ = P_probe/hν = 1.63e13 s⁻¹ | phát hiện kết hợp giới hạn bởi shot noise, hiệu suất 1 |
| E | 1 mV/m (chính), 10 µV/m | hai chế độ SNR cao / thấp |
