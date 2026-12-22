# OPEN_ISSUES — MC-RAQR

Các vấn đề của lõi nằm ở `shared-core/research/OPEN_ISSUES.md`. Không mục nào được "sửa" bằng cách đổi tham số để khớp paper.

### M1. Quy ước 2π và đơn vị trục "(Hz)" ở Fig. 7/8
- Code đọc Ω/2π = giá trị in.
- ρ21 (eq. 10) không phụ thuộc lựa chọn này, nhưng κ = d(·)/dΩ và trục tần số của hàm truyền thì có.
- Nếu tác giả dùng Ω tính bằng Hz (không nhân 2π) trong đạo hàm, κ lệch một hệ số 2π.

### M2. f_c = 3.4 GHz so với f45 = 37.4 GHz
- MFC và tín hiệu kích \|4⟩–\|5⟩ (48P3/2 → 48S1/2, 37.4 GHz), nhưng Sec. V-A đặt f_c = 3.4 GHz và Fig. 3/4 dùng sóng mang ~4 GHz. Như vậy Δx ≈ 2π·34 GHz, và đáp ứng nguyên tử gần như bằng 0.
- Code giả định Δx = 0 (lớp D). Có thể là lỗi in (37.4 → 3.4?).
- **ARC:** f45 = 37.3665 GHz; không có chuyển tiếp lưỡng cực nào của 47D5/2, 48P3/2, 48S1/2 trong 2.4–4.4 GHz. Giả thuyết lỗi in được củng cố.

### M3. Quy ước dấu của ρ21 và độ hấp thụ trong (10)–(11)
- (10) bằng conj(⟨2|ρ|1⟩), tức ρ21 của paper là ⟨1|ρ|2⟩. Khi đó hấp thụ ứng với Im ρ21 > 0.
- Với χ = Cρ21 và C < 0, eq. (11) U = U0 exp(−kpL Im χ) cho **khuếch đại**.
- (11) cũng thiếu hệ số 1/2 cho biên độ trường (n = 1 + χ/2). Trong khi đó (14)/(54) lại có πd/λp = kpL/2 (với d = L), nên không nhất quán nội bộ.
- Code dùng dấu vật lý (hấp thụ) và hệ số 1/2; có tuỳ chọn `literal=True`.

### M4. Không có phân rã Rydberg (eq. 9): ρ21 không liên tục tại Ωz → 0
- Không có phân rã \|3⟩, \|4⟩, \|5⟩, nên Liouvillian có các mode cỡ 0.4–2 kHz (bẫy dân số).
- Trạng thái dừng của (10) chỉ đạt sau ~ms. Lúc Ωz = 0 thì suy biến. Giới hạn Ωz → 0⁺ lệch tới 99% so với hệ 4 mức.
- Thêm phân rã 2π·3 kHz (thời gian sống thật của 47D/48P/48S) thì giới hạn liên tục trở lại.
- Hệ quả:
  - (10) là nhánh Ωz → 0⁺.
  - Ở chế độ "small detuning", các mode chậm bị kích thích, và băng thông giảm xuống còn ~kHz.
  - Kết luận về "băng thông" của paper (mô phỏng 10 symbol) có thể phụ thuộc mạnh vào cách xử lý trạng thái quá độ.
- **ARC (VALIDATION M-A):** phân rã thật 2π·(3974, 1742, 2997) Hz.
  - Băng thông chế độ large không đổi; chế độ small vẫn chỉ ~10 kHz.
  - (10) lệch master equation trung vị 5 %, tới 100 % ở vài vùng.
  - κ giảm 4 lần chỉ vì độ hấp thụ tĩnh (xem M5).

### M5. Ωp và hấp thụ quang học
- 3.8 µW trên chùm 1.7 mm chỉ cho Ωp ≈ 2π·2.9 MHz, không phải 10 MHz (cần μ12 ≈ 15.6 e a0).
- μ12 không được cho. Với L = 10 cm, kpL\|C\| = 1791, nên P_out ∝ exp(−1791 Im ρ21): đầu ra probe nhạy tới hàm mũ với điểm làm việc.
- **ARC (đã giải thích được phần lớn):**
  - μ34, μ45 của paper là dipole của chuỗi stretched σ+. Cùng chuỗi đó cho μ12 = 3.1669 e a0 và μ23 = 0.0241 e a0.
  - Với chùm 1.7 mm: Ωp = 2.04 MHz, Ωc = 1.04 MHz, **cùng thiếu hệ số 4.9**. Bán kính 1/e² ≈ 0.17 mm tái tạo cả hai giá trị in (10 và 5.04 MHz). "1.7 mm" nhiều khả năng là 0.17 mm (bán kính).
  - Với μ12 của chuỗi: kpL\|C\| = 886. Hệ số mũ vẫn rất lớn: một dịch chuyển Im ρ21 cỡ 1.5e-3 do phân rã kHz đã làm κ giảm 4 lần.

### M6. Băng thông "uniform vs non-uniform MFC" (Fig. 6) và giới hạn băng thông chiếm dụng
- Trong mô hình (15)–(17), số vạch B chỉ nhân κ với 1/√B, không làm đổi hình dạng đáp ứng tần số. Vì vậy hai sơ đồ MFC có cùng băng thông chuẩn hoá.
- Quan trọng hơn: nếu N sóng mang mang dữ liệu, mỗi sóng mang băng Bs/N, thì mọi ánh xạ IF giữ các băng rời nhau đều cần dải IF ≥ Bs. MFC chỉ sắp xếp lại, không nén được băng.
- Do đó băng thông tín hiệu lớn nhất bị chặn bởi băng thông nguyên tử (của hệ 5 mức), không phải bởi cách chọn comb.
- Lợi ích của MFC (Fig. 3/4) chỉ đúng với **sóng mang thưa** (khoảng cách ≫ băng chiếm dụng).
- Paper chưa tách bạch "dải trải sóng mang" và "băng thông thông tin".

### M7. Fig. 5(b) vạch băng thông 3 dB ~0.6 MHz
- Giá trị này cỡ băng thông của RAQR thường, mâu thuẫn với 9.2/14.7 MHz của MC-RAQR ở Fig. 6. Paper cũng ghi 14.7 MHz/21× và ">16 MHz/28×" ở hai chỗ khác nhau.

### M8. Mơ hồ khoảng cách ở Fig. 11
- Với Δf = Bs/N (N = 10), c/(2Δf) = 94 m tại 16 MHz. Mục tiêu ở 580–710 m nên bị gập (aliasing).
- Mô phỏng: tìm trong cửa sổ 500–800 m thì RMSE ≈ 110 m từ 8 MHz. Tìm trong [0, c/2Δf) thì sai hoàn toàn.
- Paper báo 0.3–1 m. Để đạt được cần prior khoảng cách < c/(2Δf) hoặc cách chọn Δf khác, nhưng paper không nêu.

### M9. CRB (40)/(41)
- Đại số đúng (khớp FIM số tới 1e-15), nhưng có hai điểm cần lưu ý:
  - Kết quả dùng i = 1..N, còn sóng mang được đánh số 0..N−1 (eq. 1, 28). Bản thân (16) dùng (m − 1), còn (30) dùng m.
  - α̃_k = α_k e^{−j4π f_c r_k/c} được coi là đã biết. Vì vậy CRB phụ thuộc gốc chỉ số và lạc quan khoảng 1.8 lần so với trường hợp α chưa biết.
- So sánh "nhỏ hơn 1/\|κ\|² so với radar thường" phụ thuộc đơn vị của κ (κ ~1e9 mang thứ nguyên), nên không phải phép so sánh không thứ nguyên.

### M10. Appendix B
- Eq. (53) có 4 số hạng bậc 7 (Δc⁴ thay vì Δc⁵), một số hạng in lặp, và thiếu +32Δc⁴Ωc²Ωp².
- Ký hiệu Δs không được định nghĩa (đã xác nhận Δs = Δx).
- Ký hiệu thanh trên/dưới (ō, o̲) dễ lẫn.
- Lemma 2 / (14) viết đạo hàm theo "Ωe,m" (chưa định nghĩa) thay vì Ωy,m.
- Bản sửa có trong `model.appB_coeffs(variant="corrected")`.

### M11. Mô hình đường bao MFC (giả định của Lemma 1, bước (a))
- B vạch comb có đường bao dạng xung tại f_rep, không phải biên độ hằng Uy. Bước (a) bỏ các phách comb–comb.
- Nếu f_rep ≫ băng thông nguyên tử, nguyên tử chịu kích đa tần (cần xử lý Floquet), không phải Ωz = Ωy hằng số.
- Chưa kiểm chứng bằng mô phỏng miền thời gian. Đây là hướng nghiên cứu tiếp.

### M12. Tham số thiếu
- Δc, Δx, mốc Ωa/Ωy/Δa của từng hình, μ12 (ARC: 3.1669 e a0 theo chuỗi stretched), Fp, U0, Pl, Ae, η, d mảng, J, Pc, βi, SNR của Fig. 10/11, δ của non-uniform MFC, tốc độ lặp MFC của Fig. 6/9.

### M13. Chuyển tiếp lân cận và giả định phân cực (phát hiện nhờ ARC)
- Dipole in trong paper ngầm định phân cực σ+ thuần và toàn bộ nguyên tử ở trạng thái stretched (bơm quang hoàn toàn). Paper không nêu điều này.
- Khi đó chuỗi gần như kín: chuyển tiếp lân cận gần nhất lệch ≥ 2.8 GHz, dịch mức ≤ 41 kHz.
- Nếu trường 37.37 GHz có thành phần σ− với tỉ lệ công suất p, nó kích 48P3/2 → 49S1/2 (lệch 202 MHz, dipole 1246 e a0). Dịch mức khoảng 1.9 MHz × p tại Ωy = 40 MHz, cùng cỡ băng thông tín hiệu.
- Nguyên tử không ở trạng thái stretched (bơm quang không hoàn toàn, hơi nóng) thấy chuỗi dipole khác (ví dụ π: 2.59, 1443, 1041 e a0), nên thực chất là một tổng của nhiều hệ 5 mức.
- Code: `arc_cs.field_neighbors`, `run_figs.arc`. Mô hình 6 mức có mức phụ 49S1/2 là cách kiểm tra đầy đủ (chưa làm).

### M14. Hướng fit tham số (2026-12-11, VALIDATION M-F)
- Đường kính chùm fit được: 0.35 mm làm cả Ωp và Ωc khớp (0.5 %). Có thể paper in nhầm 1.7 mm, hoặc dùng định nghĩa khác (vd. thấu kính hội tụ trong cell). Không kiểm được.
- Δc = 19.6, Δx = 22.9 MHz khớp 5/6 hình dạng của Fig. 7/8 nhưng làm băng thông Fig. 6 sụp còn 10 kHz. Như vậy Fig. 7/8 và Fig. 6/9 nhiều khả năng không được tính ở cùng một điểm làm việc.
- Mức "thường" 48 Mbps của Fig. 9 thấp hơn mọi LO cho được dưới chuẩn SNR của chính Fig. 9.
