# OPEN_ISSUES — Harnessing

Các vấn đề của lõi (bug transit trong `getSteadySolution.m`, độ chính xác của phương trình chuẩn…) nằm ở `shared-core/research/OPEN_ISSUES.md`.
Mỗi mục ghi: vị trí trong paper, vị trí trong code, giá trị paper và mô phỏng, nguyên nhân có thể, cách kiểm tra. **Chưa mục nào được "sửa" bằng cách đổi tham số.**

### H1. Dấu trong phân số liên tục eq. (8) / (66) / (67)
- Code: `shared-core/python/utils/tests/test_nlevel_core.py` (T5, T5b).
- Công thức in trong paper lệch 5.1e-2 so với master equation. Dạng đã sửa: ρ21 = −i(Ωp/2)/(γ21 − iΔp + (Ωc/2)²/(γ31 − i(Δp+Δc) + (Ω_RF/2)²/(γ41 − i(…)))) khớp tới 1e-13.
- Đây là lỗi in, không ảnh hưởng các kết quả số khác, vì code dùng master equation.

### H2. Ký hiệu trong eq. (7) và C0
- Trong ma trận Lindblad (7), vị trí (4,3) in là γ42ρ42.
- Dấu của C0 và ký hiệu ℘12 không nhất quán: "p12 = (2.5 e a0)²" được hiểu là μ12 = 2.5 e a0.
- Repo gốc dùng 4.5022 e a0. Độ nhạy: α tăng 3.24 lần (PARAMETER_REGISTRY).
- **Đã giải quyết bằng ARC:** dipole π (6S1/2 m1/2 → 6P3/2 m1/2) là 2.5857 e a0, cùng chuỗi π với μ_RF = 1443.48 e a0 (khớp 1443.459). Vì vậy 2.5 e a0 là giá trị làm tròn đúng. Giá trị 4.5022 của repo xấp xỉ phần tử ma trận rút gọn (Steck 4.4786), không phải dipole của một cặp mức con.

### H3. Ω_LO tối ưu: 4.23 (giải tích) vs 4.67 (QuTiP) vs 1.3 MHz (mô phỏng)
- Paper: Fig. 6(a), eq. (79), Sec. IV-B. Code: `model.kappa_numeric`, `run_figs.core`.
- P_out = P_in·exp(αΛ) với α = kp L C0 Ā = 17.8. Hệ số mũ dịch cực đại của |dP_out/dΩ| xuống 1.2–1.3 MHz.
- Mọi α > 0 đều cho tối ưu < Γ/√3 = 4.23 MHz. Vì vậy 4.67 MHz không thể đạt được với Ωp, Ωc, γ2 của paper.
- Fig. 6(a) (tỉ số P_out ≈ 2.5) ngầm định α ≈ 1.7. Giả thuyết: L = 1 mm hoặc N0 nhỏ hơn 10 lần. Cả hai chưa được xác nhận.
- ARC: dữ liệu nguyên tử thật cho α = 19.9 và tối ưu 1.25 MHz. Ωp tính từ công suất (8.68 MHz) cho α = 17.4 và tối ưu 1.50 MHz. **Không** giải quyết được.
- Cách kiểm tra: lấy code QuTiP và tham số thật của tác giả. Thử Doppler (repo có sẵn hạ tầng velocity class), vì Doppler làm Γ hiệu dụng lớn hơn và có thể đẩy tối ưu lên trên 4.23.

### H4. Dải động tuyến tính, eq. (55)–(58)
- (55) in Λ″ ở chỗ cần Λ‴.
- (56) có lỗi in: P(3Δf) và chiều bất đẳng thức.
- (58) cho cận bậc 3 là √(6ε|Λ′|/|Λ‴|). Định nghĩa THD với cos³ = (3cos + cos3)/4 cho √(24ε|Λ′|/|Λ‴|), lớn hơn 2 lần: 0.846 vs 1.692 MHz tại ε = 1 %.
- Code: `model.ldr_bounds`.

### H5. Độ dốc LO-free khi R ≫ 1 (Fig. 8)
- eq. (49)–(50): G(R) tăng theo R², nên SNR giảm −40 dB/dec. Fig. 8 vẽ −20 dB/dec.
- Biến thể "chỉ giữ hệ số phạt" (`G_variant="penalty"`) cho −20.2 dB/dec. Có thể paper đã vẽ biến thể này.
- Code: `model.G_of_R`, `run_figs.snr`.

### H6. Thứ nguyên của các công thức nhiễu và SNR (36)–(52)
- (46), (47), (50), (52) trộn công suất quang (W), dòng (A²) và trường (V²/m²) mà không có hệ số chuyển đổi rõ ràng.
- Kết quả:
  - LO-free lệch cố định +27 dB so với các nhãn Fig. 5, dù các bước giữa nhãn khớp.
  - LO-dressed thấp hơn hệ thường 55 dB, trong khi paper báo cao hơn.
  - eq. (51) cho 32.8 so với 38.15 µV/cm/√Hz.
- (37): ħf (paper) so với hf (Callen–Welton) làm NEF lệch hệ số 2π. Lựa chọn này nằm trong registry (D/A), chưa đủ giải thích 55 dB.
- Cần: biểu thức chuyển κ (W/(rad/s)) sang dòng PD và sang trường của tác giả.
- ARC: đổi sang dữ liệu nguyên tử thật chỉ dịch khoảng cách 0–3.5 dB, nên nguyên nhân không nằm ở tham số nguyên tử.

### H7. Mutual information, eq. (60)
- Paper nhân với ln 2 thay vì log2 e (hoặc chia ln 2). Hai cách đổi đơn vị chênh nhau 2.08 lần.
- Giá trị khoảng 20 bit ở −30 dBm không tái tạo được, vì phụ thuộc H6.

### H8. Fig. 8 và Fig. 10a mâu thuẫn nhau
- Cùng máy thu thường, cùng B: Fig. 8 ngầm định mức nhiễu khoảng −105 dBm, Fig. 10a khoảng −73 dBm, lệch khoảng 30 dB.
- Mô phỏng cho −100.6 dBm (kTB + G_LNA), nhất quán với Fig. 8.

### H9. Số liệu blockade (Sec. IV-B)
- Thể tích blockade in 1.2e-13 m³; 4πr_b³/3 với r_b = 13 µm là 9.2e-15 m³.
- N_b = η_R N0 V: paper 0.02, tính lại 1.76 (V của paper) hoặc 0.135 (V đúng).
- Cận η_R ≲ (Ωp/Ωc)² = 64, không phải 3e-4.
- **ARC:** C6(47D5/2) = −1.21 (m = 1/2) / +0.34 (m = 5/2) GHz µm⁶, gần một cực tiểu Förster. Khi đó r_b = (\|C6\|/ħΓ)^(1/6) = 3.9–4.8 µm với Γ = 2π·100 kHz, không phải 13 µm.
- **Phát hiện mới:** η_R ≲ 3e-4 là quy tắc của probe yếu, nhưng ở đây Ωp = 8Ωc. Trạng thái dừng của chính mô hình (phân rã Rydberg cỡ kHz, không có mất mát do transit) cho η_R = ρ33+ρ44 = 0.72 tại Ω_LO,opt. Do đó N_b = 8.6–16 ≫ 1.
- **Kết luận cũ không còn đứng được:** giả định "nguyên tử độc lập" không tự nhất quán trong mô hình của paper. Trong cell thật, mất mát do transit (cỡ 100 kHz với chùm 0.76 mm) sẽ giảm η_R; muốn định lượng cần thêm transit vào mô hình (repo gốc có sẵn).

### H10. Fig. 4: quỹ tích đỉnh và ngưỡng R = 1
- Quỹ tích Δc/2π = ±R MHz ngầm định Γ_FWHM = 2 MHz. Với tham số paper, Γ_FWHM (số) = 5.64 MHz, nên quỹ tích là ±2.82R và ngưỡng tách hai đỉnh là R = 0.30.
- Có thể paper chuẩn hoá theo một Γ khác (giống H3).

### H11. Các giả định lớp D (không có trong paper)
- |h|² = 1, V_int, N_atoms, Θ heterodyne, TIA, F_conv = 1, T2 = 2/Γ, định nghĩa SQL, ε_THD = 1 %.
- Độ nhạy định tính ghi trong PARAMETER_REGISTRY.

### H12. Hướng fit tham số (2026-12-11, VALIDATION mục 10)
- Fit độ sâu quang theo Fig. 6(a) cho s = 0.188 (L hiệu dụng 1.9 mm), nhưng hai điểm của chính Fig. 6(a) đòi hai giá trị khác nhau (0.86 / 0.18). Có thể P_in hoặc trục của Fig. 6(a) khác với văn bản. Chưa kiểm được.
- Không Ωp nào thỏa cả Fig. 4 (FWHM 2 MHz) lẫn Fig. 6(a) (4.67 MHz). Không lựa chọn loại D nào của mô hình nhiễu đưa lợi thế LO-dressed về dương.
- Bộ fit chỉ dùng cho nghiên cứu so sánh kiến trúc (ladder-6level `fitsets`), không thay bộ tham số chính.
