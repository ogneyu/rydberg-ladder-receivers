# ladder-6level — nghiên cứu thiết kế mô hình 6 mức bậc thang

Branch `ladder-6level` (worktree `ladder-6level`). Không commit; chỉ **thêm** file.
Lõi N mức và hàm ARC được import theo đường dẫn từ `../shared-core/python/utils/{nlevel.py, arc_cs.py}` (xem `python/ladder6/__init__.py`; có thể đổi bằng biến môi trường `RYDBERG_SHARED_CORE`).

**Câu hỏi:** dựng mô hình 6 mức bậc thang (như MC-RAQR) sao cho vừa có ý nghĩa cải thiện, vừa so sánh được với mô hình 4 mức (Harnessing) và 5 mức (MC-RAQR).

## File

| File | Nội dung |
|---|---|
| `python/ladder6/params.py` | registry A/B/C/D: một bộ tham số vật lý duy nhất (MC-RAQR + ARC), ràng buộc, thước đo |
| `python/ladder6/model.py` | mô hình bậc thang tổng quát cho 6 kiến trúc; transit (mô hình repo); đọc BCOD; κ_E, băng thông, dung lượng; trung bình Doppler (kiểm tra) |
| `python/ladder6/design.py` | `levels check screen compare refine refine_paperlike doppler dualband nestfix fitsets` |
| `python/ladder6/dopt.py` | tối ưu lại có Doppler: bộ đánh giá Doppler gộp mọi lớp vận tốc (nhanh hơn 50–130 lần), sàng lọc, tối ưu lồng nhau (dung lượng và SER), kiểm tra lồng nhau, báo cáo |
| `results/ladder6/` | `run_log.txt`, `refine_log.txt`, `doppler_log.txt`, `dualband_log.txt`, `fitsets_log.txt`, `nestfix_log.txt`, hình `compare_*.png`, dữ liệu `screen_*.npz`, `optimum_*.npy`, `dualband_transit.npy` |
| `research/*.md` | 4 tài liệu |

```bash
cd ladder-6level/python
python -m ladder6.design levels check screen compare   # ~15 phút (levels cần ARC)
python -m ladder6.design refine refine_paperlike       # ~25 phút
python -m ladder6.design doppler                       # ~40 phút
python -m ladder6.design dualband                      # ~15 phút (máy thu hai băng)
python -m ladder6.design fitsets nestfix               # ~40 phút; cần `run_figs fit` của hai branch kia trước
python -m ladder6.dopt verify screen refine nestcheck ser report   # ~4 giờ; tối ưu lại có Doppler (L-DO)
```

## Sáu kiến trúc (cùng nguyên tử, laser, phân rã, cách đọc, giới hạn vi ba)

Thang: \|1⟩ 6S1/2 → \|2⟩ 6P3/2 → \|3⟩ 47D5/2 → \|4⟩ 48P3/2 (6.945 GHz) → \|5⟩ 48S1/2 (37.37 GHz) → \|6⟩ 48P1/2 (34.93 GHz).

| Mã | Số mức | Tín hiệu + LO | Trường phụ | Quan hệ |
|---|---|---|---|---|
| 4L | 4 | 47D–48P | — | kiểu Harnessing (LO-dressed) |
| 5L | 5 | 48P–48S | AUX 47D–48P | MC-RAQR |
| 6La | 6 | 48P–48S | AUX 47D–48P, mặc áo 48S–48P1/2 | 5L + mức 6 (lồng nhau) |
| 6Lb | 6 | 48S–48P1/2 | AUX 47D–48P, AUX2 48P–48S | tín hiệu ở bậc trên cùng |
| 5Lc | 5 | 47D–48P | mặc áo 48P–48S | 4L + mức 5 (lồng nhau) |
| 6Lc | 6 | 47D–48P | mặc áo 48P–48S, 48S–48P1/2 | 4L + mức 5, 6: kết hợp chuỗi tín hiệu Harnessing với trường phụ kiểu MC |

## Giải thích

**1. Vì sao cần một bộ tham số chung.** Hai paper dùng cell, laser và giả định khác nhau. Một phần tham số in trong paper không nhất quán (xem hai branch kia). So sánh chỉ có nghĩa khi mọi kiến trúc dùng cùng nguyên tử và cùng laser, và mỗi kiến trúc được **tối ưu riêng** các trường vi ba trong cùng giới hạn. So sánh ở các điểm làm việc chọn tuỳ ý (như các hình của paper) phụ thuộc vào lựa chọn đó.

**2. Mô hình.** Phương trình Lindblad bậc thang N mức (lõi shared-core). Mỗi bước có lệch tần Δk = ω_trường − |ω_chuyển tiếp|, năng lượng hệ quay E_{k+1} = E_k − dir_k Δk; bước "xuống" (47D → 48P → 48S) có dir = −1. Công thức này tái tạo đúng eq. (6) của MC-RAQR.

Phân rã:
- 6P3/2: γ2.
- Mỗi mức Rydberg: tốc độ ARC ở 290 K (MC-RAQR bỏ qua).
- Biến thể vật lý thêm transit theo mô hình repo: mọi mức → \|1⟩ với γ_t = 2π·171 kHz.

Tín hiệu là điều biến biên độ nhỏ của Rabi trên chuyển tiếp tín hiệu. Hàm truyền tính bằng đáp ứng tuyến tính (iω − L0)⁻¹ (đã kiểm với RK4 trong shared-core).

**3. Đọc tín hiệu và thước đo.**
- Đọc bằng BCOD có pha LO quang tối ưu: δE_probe/E_probe = e^{−kpL Im χ0/2}·(kpL/2)·(−δIm χ cos D + δRe χ sin D).
- κ_E(f) là độ thay đổi tương đối của trường probe trên mỗi V/m trường tín hiệu, tính theo dipole của chính chuyển tiếp tín hiệu.
- Thước đo chính: dung lượng giới hạn bởi shot noise, C(B) = ∫₀ᴮ log₂(1 + 4Φ\|κ_E(f)\|²E²/B) df. Thước đo này gộp độ nhạy, băng thông và cả các đỉnh cộng hưởng, như eq. (28) của MC-RAQR.

**4. Tối ưu.**
- Bước 1: lấy mẫu ngẫu nhiên 600–4000 điểm mỗi kiến trúc.
- Bước 2: Nelder–Mead **có tính lồng nhau**. Kiến trúc con được khởi tạo cả từ tối ưu của kiến trúc cha (trường thêm ≈ 0), và ngược lại. Như vậy C*(con) ≥ C*(cha) được bảo đảm, và lợi ích đo được chính là lợi ích của mức thêm.

  Nếu không làm vậy, có thể kết luận sai. Lần chạy đầu cho "6La hơn 5L 2.2 lần", nhưng đặt 5L vào đúng điểm đó cho cùng kết quả: đó chỉ là trình tối ưu của 6La tìm được điểm 5 mức tốt hơn.

## Kết luận nhanh

Chi tiết ở VALIDATION.md (L-O, L-D, L-B). Mọi so sánh dùng cùng một bộ tham số vật lý; mỗi kiến trúc được tối ưu riêng.

1. **5 mức MC-RAQR (5L) thua 4 mức kiểu Harnessing (4L)** khi cả hai được tối ưu:
   - tỉ số C* là 0.36–0.59 (biến thể vật lý) và 0.71–0.82 (biến thể giống paper);
   - có Doppler, tỉ số còn 0.12–0.21.

   Lợi thế băng thông mà MC-RAQR báo cáo đến từ việc so với một máy 4 mức có LO yếu, không tối ưu.
2. **Thu một băng: mức thứ 6 không mang lại cải thiện đáng kể.**
   - Sau bước chiếu lồng nhau cuối, "6 mức tốt nhất / ≤ 5 mức tốt nhất" = **1.000** ở mọi B, ở cả 4 bộ tham số (vật lý, giống paper, fit_mc, fit_harn). Các con số +0.7–2.5 % báo trước đây là lỗi tối ưu. Có Doppler: 0.96–1.00.
   - Trình tối ưu thường tắt trường thêm.
   - Ngoại lệ: 6La/5L = 1.15 ở 20 MHz (giống paper). Đây là cải thiện thật, nhưng 6La vẫn dưới 4L (187.6 so với 199.2 Mbit/s).
3. **Kiến trúc tốt nhất là 4L + trường mặc áo 48P–48S (5Lc):** hơn 4L +0.5–5.5 % (vật lý), tới +22–24 % với bộ fit_harn ở 5–20 MHz. Lợi ích này thuộc về mức 5, không phải mức 6.
4. **Thu hai băng trong một cell 6 mức (6Ld) làm được nhưng không có lợi về dung lượng.**
   - Phục vụ đều hai băng thì mỗi băng chỉ còn 22–36 % so với máy 4 mức riêng.
   - Tổng dung lượng bằng 0.30–0.51 so với hai cell chia đôi công suất probe.
   - Lợi ích duy nhất là phần cứng: một cell, một bộ laser.
5. **Bộ tham số fit theo paper (VALIDATION L-F) không đổi kết luận.** 5L/4L = 0.57–0.91; mức 6 = 1.000. Bộ fit_mc khớp Fig. 7/8 nhưng thất bại ngoài mẫu (Fig. 6, Fig. 9). Bộ fit_harn vẫn lệch 2× ở Fig. 6(a).
**Tối ưu lại có Doppler (VALIDATION L-DO, 2026-12-22):** kết luận 1–4 không đổi.
   - Sau khi tối ưu lại, 5L/4L = 0.24–0.56; trước đây, khi chỉ tính Doppler tại điểm cũ, là 0.12–0.21. Về SER, 5L kém hơn 4L +5.8 đến +7.8 dB.
   - Mức 6 so với kiến trúc tốt nhất có ≤ 5 mức: 1.000–1.032 về dung lượng, 0.00 dB về SER.
   - Lợi ích thật duy nhất là 6La/5L = 1.21 ở 1 MHz, nhưng 6La vẫn dưới 4L.
   - Điểm làm việc tối ưu dịch mạnh: với 4L, Ω_LO tăng lên 3.7–13 MHz và |Δ_LO| ≈ Ω_LO.

**Nhiễu đầy đủ và méo phi tuyến (VALIDATION L-N, 2026-12-22):** kết luận về mức 6 không đổi.
   - Thêm chuỗi đọc quang, BBR trên mọi bước MW, nguồn MW, tần số và cường độ laser, QPN, cùng méo bậc 2. Mọi kiến trúc được tối ưu lại; mọi điểm tối ưu được kiểm chứng bằng RK4.
   - 16-QAM, SER 1e-3, 5 MHz: 4L 15.75, 5Lc 15.74, 6Lc 15.70 mV/m (mức 6: −0.03 dB); 6Lb 145 mV/m (+19 dB); 5L/6La không đạt (SINR tối đa 15.3 dB).
   - Ở 1 MHz: 5L +12.7 dB, 6La +12.0 dB, 6Lb +16.2 dB so với 4L.
   - Nhiễu tần số laser đẩy điểm làm việc tối ưu về Δ_LO ≈ 0, nơi 4L/5Lc/6Lc gần như miễn nhiễm với linewidth (0.1–100 kHz).
   - Nghiên cứu SER cũ (chỉ shot noise) đã bị méo giới hạn: SER RK4 tại E_req là 3.6e-2 (4L), không phải 1e-3.
   - Ở 20 MHz, không kiến trúc nào đạt 16-QAM với SER 1e-3.

6. Hệ quả cho hướng "6 mức có ý nghĩa cải thiện": trong khuôn khổ thang bậc + đọc BCOD, **không tìm thấy kiến trúc 6 mức nào cải thiện có ý nghĩa**, kể cả khi tính nhiễu đầy đủ và méo phi tuyến. Kết luận này là kết quả âm có kiểm chứng (lồng nhau, Doppler, nhiễu đầy đủ + RK4), không phải do thiếu tối ưu.

   Những hướng còn mở (OPEN_ISSUES):
   - vị trí IF tự do cho mọi kiến trúc (L11);
   - tối ưu Δp, Δc và cấu hình chùm cùng chiều khi có Doppler (phần còn lại của L1);
   - nhiễu đầy đủ kết hợp Doppler, và dung lượng C(B) với nhiễu đầy đủ (L6, phần còn lại);
   - cấu hình không phải thang bậc (V/Λ, nhiều LO từ cùng một mức).
