# VALIDATION — Harnessing (4 mức, LO-free / LO-dressed)

Chạy lại: `cd harnessing-4level/python && python -m harnessing.run_figs` (mỗi dòng `[STATUS]` in ra tương ứng một hàng dưới đây). Hình nằm ở `results/harnessing/`.
Lõi vật lý (`nlevel.py`, shared-core) đã qua 10/10 test, xem `shared-core/research/VALIDATION.md`.

Nhãn: MATCH · APPROXIMATE (khớp xu hướng hoặc gần đúng) · MISMATCH · UNVERIFIABLE (paper thiếu dữ liệu hoặc công thức không nhất quán) · BLOCKED.

## 0. Kiểm tra mô hình

| Kiểm tra | Kết quả |
|---|---|
| Hamiltonian 4 mức eq. (6), Lindblad eq. (7) (2→1, 3→2, 4→3) dựng bằng lõi N mức | Hermitian, trace 1, trị riêng ≥ 0 (qua `check_density_matrix`) |
| eq. (27) (γ3 = γ4 = 0, cộng hưởng) so với master equation | sai số tương đối 5.5e-14 → **MATCH** (quy ước dấu của paper là +j) |
| Phân số liên tục eq. (8) | chỉ đúng sau khi sửa dấu (OPEN_ISSUES H1) |

## 1. Đại lượng lõi (eq. 27–28, 77–79, 83)

| Đại lượng | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Ω_LO,opt = Γ/√3 (eq. 79) | 4.23 MHz | 4.229 MHz | MATCH |
| eq. (83) | — | 4.533 MHz | (B) |
| FWHM của EIT theo Δc (eq. 77) | 2Γ3 = 5.22 MHz | 5.64 MHz (số) | APPROXIMATE |
| argmax \|dP_out/dΩ\| (QuTiP Fig. 6a) | 4.67 MHz | 1.31 MHz (đầy đủ) / 1.19 (γ3 = γ4 = 0) | **MISMATCH** (H3) |
| Có α nào đưa tối ưu về 4.67 không | — | không; tối ưu ≤ Γ/√3 | MISMATCH |
| α suy từ Fig. 6(a) | ≈ 1.70 | 17.84 | MISMATCH (khoảng 10×) |
| Thể tích blockade 4πr_b³/3 | 1.2e-13 m³ | 9.2e-15 m³ | MISMATCH (H9) |
| N_b | 0.02 | 1.76 (V của paper) / 0.135 (V đúng) | MISMATCH |
| η_R ≲ (Ωp/Ωc)² | 3e-4 | 64 | MISMATCH |
| LDR bậc 3 tại ε = 1 % | eq. (58) | 0.846 MHz; định nghĩa harmonic cho 1.692 MHz | sai hệ số 2 (H4) |

## 2. Fig. 3: P_out theo Δc, các mức Ω_RF

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Đỉnh AT với Ω_RF = 4, 8, 12 MHz | ±Ω_RF/2 | ±2, ±4, ±6 MHz | MATCH |
| Ω_RF = 1 MHz | một đỉnh | một đỉnh | APPROXIMATE |
| Thang P_out | ~1e-5 W | 5.89 µW | APPROXIMATE |

## 3. Fig. 4: bản đồ nhiệt theo R = Ω_RF/Γ_FWHM

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Ngưỡng tách hai đỉnh | R = 1 | R = 0.30 | MISMATCH |
| Độ dốc khoảng cách đỉnh theo Ω_RF | 1 | 1.000 | MATCH |
| Quỹ tích đỉnh | Δc/2π = ±R (ngầm định Γ_FWHM = 2 MHz) | ±2.82 R | MISMATCH (H10) |

## 4. Fig. 6: P_out theo Ω tổng, LO-dressed, harmonic

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| P_out(0.2 MHz) / P_out(8 MHz) | ~8.8e-6 / 3.5e-6 W | 7.63e-6 / 1.16e-9 W | MISMATCH (H3) |
| Harmonic bậc 2 triệt tiêu tại Ω_LO,opt | ≈ 0 | tỉ số H2/H1 = 8.1e-3, 0.199, 0.515, 0.748 tại Ω_RF = 0.02, 0.5, 1.5, 3 MHz | MISMATCH |
| Harmonic bậc 3 | nhỏ | 4.9e-5 … 0.48 | MISMATCH |
| κ (dP/dΩ) | — | số 3.756e-14; giải tích 6.027e-14 W/(rad/s) | (B) |
| Giới hạn tín hiệu nhỏ ακρΩ_RF = 1 | — | Ω_RF/2π = 0.63 MHz (Fig. 6c dùng tới 3 MHz) | — |

Nguyên nhân: P_out = P_in e^{αΛ}. Với α = 17.8, số mũ làm hàm phi tuyến mạnh, nên điểm uốn của Λ (Γ/√3) không còn là điểm uốn của P_out.

## 5. Fig. 7: bản đồ công suất và dải động

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Ω_LO cực đại dải động | ~Γ/√3 | 4.34 MHz | APPROXIMATE |
| P_Rx,max | ~−90 dBm | −47.7 dBm | MISMATCH |
| P_Rx,min (mức nhiễu) | ~−165 dBm | −44.3 dBm (theo mô hình nhiễu in nguyên văn) | UNVERIFIABLE |

## 6. Fig. 5 / Fig. 8: SNR theo khoảng cách

Γ_FWHM = 5.64 MHz, A_eff = 2.799e-4 m², N_atoms = 2.218e8.

| d (m) | Thường | LO-free eq. (50) | LO-free chỉ phạt | LO-free SQL | LO-dressed κ cố định | LO-dressed κ thích nghi | LO-dressed SQL | R |
|---|---|---|---|---|---|---|---|---|
| 1 | 85.7 | 139.2 | 109.2 | 147.4 | 30.5 | −212.0 | 35.8 | 31.9 |
| 10 | 65.7 | 99.0 | 89.0 | 107.2 | 10.5 | −111.2 | 15.8 | 3.19 |
| 100 | 45.7 | 51.5 | 61.4 | 59.7 | −9.5 | −10.0 | −4.2 | 0.319 |
| 1e3 | 25.7 | −7.7 | 22.2 | 0.5 | −29.5 | −33.6 | −24.2 | 0.032 |
| 1e4 | 5.7 | −67.7 | −17.7 | −59.5 | −49.5 | −53.6 | −44.2 | 0.003 |
| 1e5 | −14.3 | −128.6 | −58.7 | −123.6 | −69.5 | −73.6 | −64.2 | ~0 |

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Thường: độ dốc | −20 dB/dec | −20 | MATCH |
| Thường: SNR tại 1 m | ~90 dB | 85.7 dB | APPROXIMATE |
| LO-free, R ≫ 1, độ dốc | −20 dB/dec | −40.2 theo eq. (50); −20.2 nếu chỉ giữ hệ số phạt | **MISMATCH** (H5) |
| LO-free, R ≪ 1, độ dốc | −60 | −60 | MATCH |
| Khoảng cách tại R = 1 | ~60–100 m | 32 m (Γ = 2 MHz cho ~90 m) | APPROXIMATE |
| Fig. 5: các bước giữa các nhãn | −40.4, −47.7, −58.0 dB | −40.2, −47.5, −59.2 dB | MATCH về hình dạng; lệch cố định +27 dB (H6) |
| LO-dressed κ cố định: độ dốc | −20 | −20 | MATCH |
| LO-dressed so với thường | cao hơn một chút | −55 dB | **MISMATCH** (H6) |
| LO-dressed SQL so với thường | +50 dB | −49.9 dB | MISMATCH |
| κ thích nghi: đỉnh / điểm nhập | ~100 m | đỉnh tại 42 m (−3.8 dB), nhập gần 100 m | APPROXIMATE |
| Độ nhạy eq. (51) | 38.15 µV/cm/√Hz | 32.8 (thay số nguyên văn, công thức sai thứ nguyên) | UNVERIFIABLE (H6) |

## 7. Fig. 9: mutual information

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| LO-dressed κ cố định tại −30 dBm | ~20 bit | 4.3 bit (log2 e) / 2.1 bit (×ln 2 nguyên văn) | UNVERIFIABLE (H7) |
| Thứ tự LO-dressed > thường | có | không | MISMATCH (hệ quả của H6) |
| κ thích nghi: MI cực đại rồi sụp | ~−40 dBm | −48 dBm | APPROXIMATE |

## 8. Fig. 10: SER (PAM/QAM)

P_Rx (dBm) cần để đạt SER = 1e-6:

| log2 M | Thường | LO-dressed | LO-dressed SQL |
|---|---|---|---|
| 3 | −82.8 | −27.1 | −32.4 |
| 4 | −79.6 | −23.9 | −29.2 |
| 5 | −76.4 | −20.7 | −25.9 |
| 6 | −73.3 | −17.6 | −22.9 |

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Thường | −58 … −48 dBm | −83 … −73 dBm | APPROXIMATE (khoảng cách giữa các bậc M khớp) |
| Mức nhiễu thường: Fig. 8 so với Fig. 10a | −105 so với −73 dBm | sim −100.6 dBm (nhất quán với Fig. 8) | MISMATCH nội bộ paper (H8) |
| Ưu thế LO-dressed | +35–40 dB | −56 dB | MISMATCH (H6) |

## 9. Đối chiếu ARC 3.10.2 và chạy lại

Chạy: `python -m harnessing.run_figs arc` (cần `pip install arc-alkali-rydberg-calculator`). Giá trị ARC là lớp C (`arc_*` trong registry). Kết quả chính ở các mục 0–8 không đổi.

| | Paper | ARC | Trạng thái |
|---|---|---|---|
| μ_RF 47D5/2 → 48P3/2 | 1443.459 e a0 | 1443.48 = dipole π (m 1/2 → 1/2); các giá trị khác: 589, 1021, 1179, 1864 | MATCH |
| μ12 ("p12 = (2.5 e a0)²") | 2.5 e a0 | 2.5857 (π, cùng chuỗi với μ_RF); σ stretched 3.167; repo 4.5022 ≈ phần tử rút gọn 4.4786 | MATCH, xác nhận cách đọc của H2 |
| f_RF | 6.9 GHz | 6.94517 GHz | APPROXIMATE (làm tròn; NEF BBR đổi 0.7 %) |
| γ2/2π | 5.2 MHz | 5.2227 MHz | MATCH |
| γ3/2π, γ4/2π ở 290 K | 3.9 / 1.7 kHz | 3974 / 1742 Hz (0 K: 2733 / 574 Hz) | MATCH (đã gồm bức xạ nền BBR) |
| λp, λc | 852 / 510 nm | 852.35 / 509.71 nm | MATCH |
| Ωp từ 20.7 µW, đường kính 0.76 mm (đỉnh Gauss) | 8 MHz | 8.68 (ARC) / 8.23 MHz (e, a0, 2.5 của paper) | APPROXIMATE (6–8 %) |
| Ωc = 1 MHz | không cho công suất | cần 5.3 mW trong cùng chùm 0.76 mm | UNVERIFIABLE (giá trị hợp lý) |
| C6 của 47D5/2 | không in | −1.21 (m = 1/2), +0.34 (m = 5/2) GHz µm⁶ | INFO (gần cực tiểu Förster; kiểm chéo Rb 60S: −138.9, đúng tài liệu) |
| Bán kính blockade r_b, Γ_EIT = 100 kHz | ~13 µm | 3.9–4.8 µm (6.5 µm nếu bỏ 2π) | MISMATCH (13 µm cần \|C6\| ~ 5e2 GHz µm⁶) |
| η_R (dân số Rydberg) và N_b | η_R ≲ 3e-4, N_b ≈ 0.02 | η_R = ρ33+ρ44 = 0.72 tại Ω_LO,opt; N_b = 8.6–16 | **MISMATCH**: giả định "nguyên tử độc lập" không tự nhất quán với chính trạng thái dừng của mô hình |

Các bộ tham số chạy lại:

| Bộ tham số | α | Γ/√3 | argmax \|dP/dΩ\| | P(0.2)/P(8) | Γ_FWHM | LO-dressed − thường tại 1 m |
|---|---|---|---|---|---|---|
| paper (kết quả chính) | 17.84 | 4.229 MHz | 1.32 MHz | 6.6e3 | 5.60 MHz | −55.1 dB |
| dữ liệu nguyên tử ARC | 19.86 | 4.226 MHz | 1.25 MHz | 1.8e4 | 5.60 MHz | −58.6 dB |
| ARC + Ωp tính từ 20.7 µW | 17.35 | 4.639 MHz | 1.50 MHz | 2.0e3 | 6.20 MHz | −55.5 dB |

Kết luận:
- **ARC xác nhận** tham số nguyên tử của paper (chuỗi π) và Ωp từ công suất laser.
- **ARC không giải quyết** H3 (α vẫn ≈ 10 lần giá trị ≈ 1.7 ngầm định trong Fig. 6a; tối ưu vẫn ~1.3 MHz chứ không phải 4.67) và H6 (khoảng cách ~55 dB). Hai sai lệch này không do dữ liệu nguyên tử.
- **ARC phát hiện thêm** lỗi ở số liệu blockade (H9).

## Tóm tắt

- **MATCH (8):** Ω_LO,opt = Γ/√3; eq. (27); vị trí đỉnh AT; độ dốc tách đỉnh; độ dốc của SNR thường; độ dốc LO-free khi R ≪ 1; độ dốc LO-dressed; hình dạng các bước Fig. 5.
- **APPROXIMATE (khớp xu hướng):** FWHM của EIT; thang P_out; khoảng cách tại R = 1; Ω_LO của dải động; đỉnh κ thích nghi; SER thường.
- **MISMATCH:** Ω_LO tối ưu theo QuTiP (4.67); Fig. 6(a) (α); triệt tiêu harmonic; ngưỡng R ở Fig. 4; độ dốc LO-free khi R ≫ 1; mức tuyệt đối LO-dressed so với thường; các số blockade; Fig. 8 và Fig. 10 mâu thuẫn nhau.
- **ARC (mục 9):** dữ liệu nguyên tử và Ωp khớp; r_b = 3.9–4.8 µm thay vì 13 µm; η_R của mô hình là 0.72 nên N_b ≫ 1.
- **UNVERIFIABLE:** độ nhạy (51); MI tuyệt đối; dải động tuyệt đối của Fig. 7. Các công thức nhiễu và SNR (46)–(52) không nhất quán thứ nguyên.

## 10. Hướng fit tham số theo paper (`run_figs fit`, log `results/harnessing/fit_log.txt`)

Người dùng đồng ý làm hướng này ngày 2026-12-11. Quy tắc:
- Chỉ fit cái paper không chốt: độ sâu quang hiệu dụng (tích N0·L) và các lựa chọn loại D của mô hình nhiễu.
- Tham số in trong paper (loại A) chỉ được quét để kiểm tra tính nhất quán, không được thay vào bộ tham số.
- Mỗi giá trị fit được thử trên những số liệu **không** dùng khi fit (OOS).

| Mục | Mục tiêu (paper) | Kết quả fit | Trạng thái |
|---|---|---|---|
| F1 hệ số độ sâu quang s (α → sα) từ Fig. 6(a), 2 điểm, 1 tham số | P_out = 8.8e-6 / 3.5e-6 W tại 0.2 / 8 MHz | s = 0.188 (α = 3.36 thay cho 17.84), tương đương L = 1.9 mm hoặc N0 = 9.2e9 cm⁻³. Mỗi điểm riêng đòi s = 0.86 và 0.18; fit chung cho 1.72e-5 / 3.27e-6 W | **MISMATCH**: còn lệch 2× ở 0.2 MHz, không tham số đơn nào khớp cả hai điểm |
| OOS: argmax \|dP_out/dΩ\| | 4.67 MHz | 2.67 MHz (trước fit 1.31) | MISMATCH (giới hạn α → 0 là Γ/√3 = 4.23) |
| OOS: thang P_out Fig. 3 | 0…1e-5 W | max 1.63e-5 W | APPROXIMATE |
| OOS: harmonic bậc 2 tại Ω_LO,opt, Ω_RF = 0.5 MHz | triệt tiêu | \|P2\|/\|P1\| = 0.059 (trước 0.199) | MISMATCH (giảm nhưng không mất) |
| F2 Ωp cần để argmax = 4.67 MHz (Fig. 6a) | 8 MHz in | ≥ 8.72 MHz | INFO |
| F2 Ωp cần để FWHM EIT = 2 MHz (Fig. 4) | 8 MHz in | 3.79 MHz | INFO |
| F2 một Ωp cho cả hai hình? | — | không, lệch 2.3× | **MISMATCH**: Fig. 4 và Fig. 6(a) ngầm định hai độ rộng vạch khác nhau |
| F3 lợi thế LO-dressed, 24 tổ hợp loại D (θ hetero/homo, h/ħ, T2 = 2/Γ, 1/Γ, 1/γ2, F_conv = 1, 2, 4) | +35…+40 dB | −62.8 … −55.7 dB | **MISMATCH**: lựa chọn tự do không đổi được khoảng cách ~95 dB, vì nó nằm ở eq. (52) sai thứ nguyên |

Kết luận: fit **không** làm Harnessing khớp paper. Các chỗ lệch chính là do cấu trúc:
- hai hình mâu thuẫn nhau về độ rộng vạch;
- công thức SNR sai thứ nguyên.

Chúng không phải do thiếu tham số. Bộ tham số "fit tốt nhất" (s = 0.188) vẫn được lưu vào `results/harnessing/fit_params.npy` để ladder-6level dùng làm bộ "fit_harn".
