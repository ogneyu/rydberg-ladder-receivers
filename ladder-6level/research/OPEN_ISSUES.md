# OPEN_ISSUES — ladder-6level (nghiên cứu thiết kế 6 mức)

Các vấn đề của lõi: `shared-core/research/OPEN_ISSUES.md`. Của hai paper: `harnessing-4level` (H1–H11) và `mc-raqr-5level` (M1–M13).
Không mục nào được "sửa" bằng cách chọn tham số để có kết quả mong muốn.

### L1. Không có Doppler
- Cả hai paper và mô hình này đều bỏ qua Doppler (nguyên tử đứng yên).
- Trong cell hơi thật, Doppler làm hấp thụ hiệu dụng nhỏ đi khoảng γ2/Γ_D (cỡ 1/70) và làm rộng EIT. Hiệu ứng này tác động lên hai bước quang (probe, coupling), chung cho mọi kiến trúc; các bước vi ba có Doppler không đáng kể.
- **Rủi ro cho kết luận:** thứ hạng giữa các kiến trúc có thể đổi nếu Doppler làm thay đổi điểm làm việc tối ưu.
- Cách kiểm tra: lấy trung bình theo lớp vận tốc tại các điểm tối ưu. Repo gốc và lõi đã có hạ tầng (T2 của shared-core).
- **Trạng thái 2026-12-22: đã tối ưu lại có Doppler** (`ladder6.dopt`, VALIDATION L-DO), cho cả hai thước đo (dung lượng và E_req của SER), ba giá trị B và sáu kiến trúc. Kết luận chính không đổi. Kết quả L-D cũ (chỉ tính Doppler tại điểm cũ) quá bi quan: 5L/4L thực tế là 0.24–0.56, không phải 0.12–0.21. Lợi ích thật duy nhất của mức 6 là 6La/5L = 1.21 ở 1 MHz, nhưng 6La vẫn dưới 4L.
- Còn mở:
  - Δp và Δc chưa được tối ưu (đang cố định bằng 0); khi có Doppler, chúng có thể bù cho nhau;
  - độ dài cell và Ωp, Ωc chưa được tối ưu lại;
  - chưa xét cấu hình probe và coupling cùng chiều (APL 129, 014003 (2026) báo LO tối ưu nhỏ hơn 17.6 lần);
  - mô hình 1D, bỏ qua Doppler vi ba.

### L2. Transit và độ dài cell
- Transit (mô hình repo, γ_t = v̄/(w√(2 ln 2)) = 2π·171 kHz với w = 0.17 mm) không có trong hai paper.
- Khi có transit, cell 10 cm của MC-RAQR **mờ đục quang học**: biên độ trường probe chỉ còn 3e-13 tại mốc large. Cell 10 cm chỉ trong suốt khi không có phân rã: dân số bị bẫy ở mức Rydberg (~79 %) tạo EIT gần hoàn hảo.
- Biến thể vật lý vì vậy dùng cell 1 cm (Harnessing). Đây là lựa chọn lớp A của paper kia, không phải tham số được fit.
- Khi thêm Doppler (L1), cần xem lại độ dài cell tối ưu.

### L3. Dân số Rydberg rất lớn
- Ωp = 10 MHz ≫ Ωc = 5 MHz là chế độ probe mạnh. Dân số Rydberg là 0.79 khi không có transit và 0.63 khi có transit (mốc large của MC-RAQR).
- Với dân số này, tương tác Rydberg–Rydberg (blockade) không còn nhỏ (harnessing H9: N_b ≫ 1).
- Mọi kiến trúc đều dùng cùng Ωp, Ωc nên so sánh vẫn công bằng. Tuy vậy giá trị tuyệt đối đáng ngờ.

### L4. Phân cực và trạng thái stretched
- Chuỗi m (6S m1/2 → … → 48P1/2 m−1/2) giả định bơm quang hoàn toàn và phân cực thuần. Trường của mức 6 là σ−, các trường khác là σ+.
- Nếu phân cực không thuần, chuyển tiếp 48P3/2 → 49S1/2 (cách 0.20 GHz) bị kích (mc-raqr-5level M13).
- Mức 6 = 48P1/2 được chọn vì có khoảng cách an toàn tới chuyển tiếp lân cận lớn nhất (1.76 GHz) trong các ứng viên có dipole mạnh (`design.levels`).

### L5. Đỉnh cộng hưởng của đáp ứng tần số
- Nhiều điểm làm việc có đỉnh +20…+40 dB ở tần số cao (cộng hưởng trạng thái mặc áo). "κ tại DC + dải phẳng" vì vậy chưa phản ánh hết khả năng.
- Thước đo dung lượng giả định cân bằng kênh lý tưởng, không water-filling, và tín hiệu có PSD phẳng trên [0, B].
- Có thể tăng dung lượng thêm bằng cách đặt IF tại đỉnh cộng hưởng (băng thông qua). Chưa làm.

### L6. Mô hình nhiễu của thước đo dung lượng — ĐÃ GIẢI QUYẾT cho SER (VALIDATION L-N, 2026-12-22)
- `python/ladder6/noise.py` thêm: chuỗi đọc quang (η, TIA, LO RIN), BBR trên mọi bước MW, AM/PM nguồn MW, tần số và cường độ laser, QPN (SQL), cùng méo phi tuyến bậc 2 (Volterra). Mọi điểm tối ưu đã được kiểm chứng bằng RK4.
- Kết luận về mức 6 không đổi. Phát hiện mới: nghiên cứu SER cũ đã bị méo giới hạn. 20 MHz không đạt 16-QAM với SER 1e-3. 5L/6La không đạt ở 5 MHz khi linewidth ≥ 0.1 kHz.
- Còn mở:
  - nhiễu đầy đủ cùng Doppler (L1/L-DO) chưa kết hợp;
  - thước đo dung lượng C(B) chưa tính lại với nhiễu đầy đủ;
  - quy ước shot 4Φ so với 2Φ (3 dB, chung cho mọi kiến trúc);
  - nhiễu laser có màu hoặc tương quan (khoá chung một cavity);
  - méo bậc ≥ 3 chỉ được kiểm bằng RK4, không có trong hàm mục tiêu tối ưu.

### L7. Tối ưu chỉ là cục bộ
- Lấy mẫu ngẫu nhiên (600–4000 điểm), sau đó Nelder–Mead từ 2 điểm tốt nhất với 250 lần đánh giá. Không gian 6 chiều (6La/6Lb/6Lc) còn thưa.
- Kết luận "kiến trúc X tốt hơn" chỉ chắc khi chênh lệch vượt xa mức cải thiện do tối ưu cục bộ mang lại (VALIDATION ghi cả hai).
- Đã gặp 3 lần "lợi ích" giả do trình tối ưu (6La/5L 2.2×; cell hai băng +34 %; 6Lc/5Lc +0.7–20 %). Từ 2026-12-11, `refine` kết thúc bằng bước chiếu: mỗi kiến trúc cha được đánh giá tại điểm tối ưu của kiến trúc con. Kiểm tra này loại được lợi ích giả, nhưng vẫn chưa bảo đảm tối ưu toàn cục.

### L8. Lớp MFC (comb) không được mô hình hoá
- Comb của MC-RAQR (nhiều sóng mang thưa, κ ∝ 1/√B) là một lớp ghép kênh dùng được cho mọi kiến trúc. Ở đây chỉ so sánh **cấu trúc mức** với một LO đơn.
- Lợi thế thật của MC-RAQR (thu nhiều sóng mang cách xa nhau) không nằm trong phép so sánh này.

### L9. Giới hạn vi ba và tần số
- Mọi Rabi vi ba ≤ 2π·40 MHz, |Δ| ≤ 2π·30 MHz (lớp D, theo trục Fig. 7). Kết quả tối ưu có thể nằm ở biên; VALIDATION ghi các điểm tối ưu.
- Ba kiến trúc nhận tín hiệu ở tần số sóng mang khác nhau (6.945 / 37.37 / 34.93 GHz). Thước đo theo trường (V/m) không tính khác biệt về suy hao đường truyền giữa các băng.

### L10. Giả định của phép thử máy thu hai băng (`design.dualband`)
- Hai tín hiệu (6.945 GHz trên 47D–48P và 34.93 GHz trên 48S–48P1/2) được đặt vào hai dải IF **không chồng nhau** ([0, B] và [B, 2B], thử cả hai thứ tự). Tính toán ở chế độ tuyến tính: bỏ qua xuyên điều chế giữa hai băng; với E = 1 mV/m (Rabi tín hiệu ~ kHz) giả định này hợp lý nhưng chưa kiểm bằng RK4 hai tông.
- Một bộ thu cân bằng với **một** pha LO quang chung cho hai băng (chọn trên lưới 16 điểm). Nhiễu shot trắng nên dung lượng hai dải IF cộng được.
- Baseline băng B là hệ 4 mức 6S–6P–48S1/2–48P1/2 ("4LB"). Nó dùng cùng Ωc = 5.04 MHz, nhưng laser coupling thực tế khác (tới 48S, cần công suất khác); điều này không mô hình hoá. Tốc độ phân rã: 48S, 48P1/2 theo ARC.
- So sánh "hai cell nửa công suất probe" tương đương giảm thông lượng photon Φ đi một nửa (E → E/√2 trong công thức dung lượng). Phép so sánh này không tính chi phí phần cứng (2 laser coupling, 2 cell, 2 bộ thu so với 1 cell + 1 nguồn vi ba phụ).
- Chưa có Doppler cho phương án hai băng.
- Kết quả (VALIDATION L-B): khả thi nhưng không có lợi về dung lượng. Mục tiêu "tổng" bỏ hẳn băng B; mục tiêu "công bằng" giữ 22–36 % mỗi băng.

### L11. Vị trí dải IF
- Mọi bảng C* ở L-O và L-D đặt tín hiệu ở IF [0, B]. Phần L-B cho thấy đặt ở [B, 2B] tăng C* của 4L thêm 12 % (5 MHz) và 34 % (1 MHz), nhờ đỉnh cộng hưởng của đáp ứng (L5).
- So sánh giữa các kiến trúc với vị trí IF tự do chưa được làm lại. Tỉ số giữa các kiến trúc có thể đổi; đặc biệt 5L có đáp ứng phẳng rộng hơn nhưng κ thấp hơn.
