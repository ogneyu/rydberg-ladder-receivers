# VALIDATION — ladder-6level

Log: `results/ladder6/run_log.txt` (levels, check, screen, compare), `refine_log.txt`, `doppler_log.txt`.
Nhãn: MATCH · APPROXIMATE · MISMATCH · UNVERIFIABLE · BLOCKED · INFO. Đây là nghiên cứu thiết kế nên phần lớn kết quả là INFO (không có số liệu paper để so).

## L-C. Kiểm chứng mô hình

| Kiểm tra | Kết quả | Trạng thái |
|---|---|---|
| Ma trận mật độ hợp lệ (6 kiến trúc × 30 điểm ngẫu nhiên) | herm ≤ 4e-15, trace 2e-16, trị riêng ≥ 0, residual ≤ 2e-16 | MATCH |
| 5L == code `mc-raqr-5level` (operators5/transfer5, phân rã ARC, tắt transit), 20 điểm | sai khác 0.0 (ρ21 và độ lợi Re/Im tại DC, 10 kHz, 1 MHz, 10 MHz) | MATCH |
| 4L == `mc-raqr-5level` operators4, 20 điểm | 0.0 | MATCH |
| 6La với Ω_b = 0 == 5L (tắt / bật transit) | 1.5e-10 / 5.4e-9 | MATCH |
| 6La liên tục khi Ω_b/2π = 10 Hz | 3.8e-5 / 5.0e-9 | MATCH |
| 6La với Ω_b/2π = 1 kHz | lệch 39 % khi tắt transit; 5e-5 khi bật | INFO: không có transit thì trường kHz đã đủ làm đổi trạng thái dừng, vì nó cạnh tranh với phân rã Rydberg cỡ kHz |
| 6Lc, 5Lc với trường mặc áo tắt == 4L | 8.2e-12 | MATCH |
| Giá trị ARC trong registry so với ARC tính trực tiếp | < 1e-4 | MATCH |
| Hội tụ trung bình Doppler (1467 → 2267 lớp, dải dày ±40 → ±80 m/s) | thay đổi ≤ 2e-5 | MATCH |

Dân số Rydberg tại mốc large của MC-RAQR: 0.79 khi tắt transit, 0.63 khi bật (OPEN_ISSUES L3).
Biên độ trường probe sau cell 10 cm có transit: 3e-13. Vì vậy biến thể vật lý dùng cell 1 cm, có độ truyền qua 5.6 % (L2).

## L-L. Chọn mức thứ 6 (ARC)

Mức được chọn là **48P1/2 m−1/2**: trường σ− 34.926 GHz, dipole 1081 e a0, xuyên nhiễu gần nhất cách 1.76 GHz (trường AUX tác động lên 48P1/2 → 47D3/2), cách các trường khác 2.44 GHz. Bảng ứng viên đầy đủ ở PARAMETER_REGISTRY.

## L-S. Sàng lọc ngẫu nhiên (trích `run_log.txt`)

κ_E tại DC tốt nhất (m/V) với dải phẳng ±3 dB ≥ mục tiêu, biến thể vật lý:

| Dải phẳng ≥ | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc |
|---|---|---|---|---|---|---|
| 0.5 MHz | 0.289 | 0.152 | 0.109 | 0.129 | 0.295 | 0.294 |
| 2 MHz | 0.283 | 0.041 | 0.044 | 0.032 | 0.290 | 0.289 |
| 5 MHz | 0.227 | 0.041 | 0.038 | 0.013 | 0.265 | 0.282 |
| 10 MHz | — | 0.019 | 0.018 | 7e-5 | 0.158 | 0.240 |

Biến thể giống paper: 4L 32.4 → 1.77 (dải 0.5 → 5 MHz); 5L 2.98 → 0.24; 6Lb 9.2 → 0.10; 5Lc/6Lc 35 → 2.4–3.8.

Nhiều điểm có đỉnh cộng hưởng +20…+42 dB ở tần số cao (OPEN_ISSUES L5). Vì vậy thước đo chính là dung lượng.

## L-O. Tối ưu có tính lồng nhau (trích `refine_log.txt`), E = 1 mV/m

Dung lượng tối ưu C* (Mbit/s):

| Biến thể | B | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc |
|---|---|---|---|---|---|---|---|
| vật lý | 1 MHz | 3.52 | 2.08 | 2.23 | 2.53 | 3.54 | 3.54 |
| vật lý | 5 MHz | 12.62 | 5.17 | 5.17 | 3.17 | **13.31** | **13.31** |
| vật lý | 20 MHz | 9.97 | 3.57 | 3.57 | 1.32 | **10.52** | **10.52** |
| giống paper | 1 MHz | 18.28 | 12.99 | 13.27 | 15.29 | 18.28 | 18.28 |
| giống paper | 5 MHz | 77.08 | 62.61 | 62.61 | 64.94 | **79.01** | **79.01** |
| giống paper | 20 MHz | 199.2 | 163.4 | 187.6 | 174.9 | 199.2 | 199.2 |

Tỉ số tối ưu / tối ưu, **sau bước chiếu lồng nhau cuối** (`design nestfix`, log `nestfix_log.txt`): mỗi kiến trúc cha được đánh giá lại tại điểm tối ưu của kiến trúc con, bỏ các trường thêm. Bước này nâng C* của 5Lc tại 5/20 MHz (vật lý), 5 MHz (giống paper) và của 5L tại 20 MHz. Các tỉ số 6Lc/5Lc = 1.007–1.025 báo trước đây là lỗi tối ưu: điểm đó cũng đạt được với 5 mức.

| Biến thể | B | 5L/4L (MC so với Harnessing) | 6La/5L | 6Lb/5L | 5Lc/4L | 6Lc/5Lc (riêng mức 6) | 6 mức tốt nhất / ≤ 5 mức tốt nhất |
|---|---|---|---|---|---|---|---|
| vật lý | 1 MHz | 0.59 | 1.08 | 1.22 | 1.005 | 1.000 | 1.000 |
| vật lý | 5 MHz | 0.41 | 1.000 | 0.61 | 1.055 | 1.000 | 1.000 |
| vật lý | 20 MHz | 0.36 | 1.000 | 0.37 | 1.054 | 1.000 | 1.000 |
| giống paper | 1 MHz | 0.71 | 1.02 | 1.18 | 1.000 | 1.000 | 1.000 |
| giống paper | 5 MHz | 0.81 | 1.000 | 1.04 | 1.025 | 1.000 | 1.000 |
| giống paper | 20 MHz | 0.82 | 1.15 | 1.07 | 1.000 | 1.000 | 1.000 |

Điểm tối ưu (MHz, trích):
- 4L (vật lý): Ω_LO = 0.62 / 2.35 / 3.07 tại B = 1 / 5 / 20 MHz, Δ_LO ≈ 0.8–5.7. Không chạm biên.
- 5L (vật lý, 5 MHz): Ωa = 4.62, Δa ≈ 0, Ω_LO = 7.03, Δx ≈ 0.
- Trường thêm của 6La/6Lc thường nằm ở biên dưới 100 Hz, tức trình tối ưu **tắt** nó. Ngoại lệ:
  - 6La giống paper ở 20 MHz: Ω_b = 3.17 MHz, +15 %.
  - 5Lc/6Lc vật lý: mặc áo 48P–48S nhẹ (0.35–1.2 MHz), +4–5 %.
- 6Lb thường cần AUX mạnh (15–36 MHz) và lệch tần ở biên (±30 MHz).

## L-D. Kiểm tra Doppler (trích `doppler_log.txt`), biến thể vật lý, E = 1 mV/m

Phương pháp: lấy các điểm tối ưu **không Doppler** của mỗi kiến trúc (cả ba B), tính lại với trung bình Maxwell–Boltzmann 1D (1467 lớp vận tốc, probe/coupling ngược chiều), giữ điểm tốt nhất cho mỗi B. **Không tối ưu lại khi có Doppler**, nên đây là cận dưới. Tính lồng nhau vì thế không còn được bảo đảm (ví dụ 6Lc < 5Lc ở 5 MHz).

| B | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc | 5L/4L | 6 mức tốt nhất / ≤ 5 mức tốt nhất |
|---|---|---|---|---|---|---|---|---|
| 1 MHz | 2.02 | 0.43 | 0.47 | 0.44 | 2.09 | **2.09** | 0.21 | 1.00 |
| 5 MHz | 4.79 | 0.58 | 0.58 | 0.31 | **4.93** | 4.75 | 0.12 | 0.96 |
| 20 MHz | 1.75 | 0.23 | 0.24 | 0.08 | **1.79** | 1.75 | 0.13 | 0.97 |

Độ truyền qua trường probe 0.67–0.69 cho mọi kiến trúc. Doppler trải hấp thụ ra nhiều lớp vận tốc, nên cell 1 cm trong hơn nhiều so với trường hợp không Doppler (5.6 % tại mốc large của MC-RAQR).

Nhận xét (INFO):
- Thứ tự không đổi: 4L/5Lc/6Lc vẫn hơn 5L/6La/6Lb rất xa. Khoảng cách còn **tăng lên**: 5L/4L giảm từ 0.36–0.59 xuống 0.12–0.21. Lý do có thể là kiến trúc 5L dựa vào cộng hưởng hẹp của AUX, dễ bị phân kỳ Doppler phá hơn.
- Lợi ích của mức 6 vẫn ≤ 4–10 % (6La/5L = 1.10 ở 1 MHz, nhưng trên nền 0.43 Mbit/s), trong sai số do không tối ưu lại.
- Kết luận ở mục L-O **bền vững** khi có Doppler: với thu một băng, thêm mức 6 không mang lại cải thiện đáng kể.

## L-B. Máy thu hai băng 6 mức (trích `dualband_log.txt`), biến thể vật lý, không Doppler, E = 1 mV/m mỗi băng

Cấu hình 6Ld:
- Băng A 6.945 GHz trên 47D–48P (LO_A).
- Trường phụ trên 48P–48S.
- Băng B 34.93 GHz trên 48S–48P1/2 (LO_B).
- Một cell, một probe, một bộ thu cân bằng, hai dải IF không chồng nhau.

Baseline: hai máy 4 mức riêng, 4L cho băng A và 4LB (6S–6P–48S–48P1/2) cho băng B. **Mọi máy thu được chọn cả dải IF ([0,B] hoặc [B,2B]) và pha LO quang.**

| B mỗi băng | C*_A 4L (IF thấp / cao) | C*_B 4LB (IF thấp / cao) | 6Ld "tổng": C_A, C_B | 6Ld "công bằng": C_A, C_B (tỉ lệ so với C*) | tổng 6Ld / hai cell nửa công suất |
|---|---|---|---|---|---|
| 1 MHz | 3.54 / 4.72 | 2.24 / 3.30 | 4.75, **0.00** | 0.79, 0.73 (**0.22**) | 0.89 ("tổng") / 0.30 ("công bằng") |
| 5 MHz | 12.64 / 14.13 | 7.65 / 8.72 | 14.13, **0.00** | 5.13, 2.77 (**0.36**) | 0.91 / 0.51 |

Hai mục tiêu tối ưu:
- **"tổng":** tối đa C_A + C_B.
- **"công bằng":** tối đa min(C_A/C*_A, C_B/C*_B), tức điểm chia đều của miền dung lượng.

Kết luận (INFO, **kết quả âm**):
- Tối đa tổng dung lượng thì trình tối ưu **bỏ băng B**. Nghiệm khi đó là một máy 4 mức đơn băng, với C_A = C*_A.
- Khi buộc phục vụ đều hai băng, mỗi băng chỉ còn 22 % (1 MHz) / 36 % (5 MHz) dung lượng của máy 4 mức riêng. Tổng chỉ bằng 0.30 / 0.51 so với hai cell chia đôi công suất probe.
- Nguyên nhân: băng B nằm ở bậc thứ 5 của thang. Để có đáp ứng ở 48S–48P1/2 cần trường phụ mạnh (Ω_45 ≈ 12–30 MHz) chuyển dân số xuống 48S. Trường này làm hỏng cộng hưởng LO_A, và ngược lại.
- Với thang 6 mức này, **thu hai băng có thể làm được nhưng không có lợi về dung lượng**. Lợi ích duy nhất là phần cứng: một cell và một bộ laser thay vì hai.

Kiểm tra phụ:
- 6Ld với trường phụ và LO_B tắt cho lại C*(4L): 3.536 so với 3.519. Phần chênh nhỏ là do pha LO quang chọn theo dung lượng thay vì theo độ lợi DC.
- Đặt tín hiệu ở IF cao [B, 2B] tăng C* của máy đơn băng thêm 12–34 %. Đây là nhờ đỉnh cộng hưởng; các bảng L-O và L-D đều dùng IF [0, B] (OPEN_ISSUES L11).


## L-F. Nghiên cứu 6 mức trên bộ tham số đã fit theo paper (`design fitsets`, log `fitsets_log.txt`, rồi `nestfix`)

Người dùng đồng ý làm hướng fit ngày 2026-12-11. Hai bộ tham số:
- **fit_mc:** biến thể giống paper + Δc/2π = 19.56 MHz. Giá trị này fit vào hình dạng Fig. 7/8 của MC-RAQR (mc-raqr-5level VALIDATION M-F).
- **fit_harn:** tham số Harnessing (Ωp 8, Ωc 1 MHz, γ 5.2 MHz / 3.9 / 1.7 kHz theo bậc thang, μ12 2.5 e a0, P_in 20.7 µW, chuỗi π) + N0·L nhân s = 0.188. Giá trị s fit vào Fig. 6(a) (harnessing VALIDATION mục 10).

Cả hai đều không transit, đọc BCOD, E = 1 mV/m. C* (Mbit/s) sau bước chiếu lồng nhau:

| Bộ | B | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc | 5L/4L | 6 mức tốt nhất / ≤ 5 mức tốt nhất |
|---|---|---|---|---|---|---|---|---|---|
| fit_mc | 1 MHz | 16.70 | 12.72 | 12.72 | 12.49 | 16.70 | 16.70 | 0.76 | 1.000 |
| fit_mc | 5 MHz | 75.80 | 62.63 | 62.63 | 52.79 | 76.27 | 76.27 | 0.83 | 1.000 |
| fit_mc | 20 MHz | 194.1 | 148.2 | 152.6 | 90.0 | 194.1 | 194.1 | 0.76 | 1.000 |
| fit_harn | 1 MHz | 5.56 | 3.18 | 3.18 | 3.22 | 5.56 | 5.56 | 0.57 | 1.000 |
| fit_harn | 5 MHz | 8.95 | 7.60 | 7.60 | 6.62 | 10.93 | 10.93 | 0.85 | 1.000 |
| fit_harn | 20 MHz | 13.14 | 12.00 | 12.00 | 3.67 | 16.32 | 16.32 | 0.91 | 1.000 |

Nhận xét (INFO):
- Với bộ fit, kết luận **không đổi**:
  - 5L (MC-RAQR) vẫn thua 4L, tỉ số 0.57–0.91;
  - mức thứ 6 không thêm gì (1.000 ở mọi B);
  - lợi ích thật duy nhất của 6 mức là 6La/5L = 1.03 (fit_mc, 20 MHz), nhưng 6La vẫn dưới 4L.
- Với fit_harn, trường phụ 48P–48S (5Lc) tăng 22–24 % so với 4L ở 5–20 MHz. Đây là lợi ích lớn nhất trong cả nghiên cứu, nhưng nó thuộc về **mức 5**, không phải mức 6.
- Cảnh báo về bộ fit_mc: Δc = 19.6 MHz khớp Fig. 7/8 nhưng thất bại ngoài mẫu (băng thông Fig. 6 còn 10 kHz, Fig. 9 còn 34 so với 124 Mbps). Vì vậy bộ này không đáng tin hơn bộ "giống paper".

## L-DO. Tối ưu lại khi có Doppler (`python -m ladder6.dopt verify screen refine nestcheck ser report`, log `dopt_log.txt`), 2026-12-22

Mục này giải quyết L1. Mọi kết quả không Doppler ở các mục trên được **giữ nguyên**: các file `optimum_*.npy`, `ser_optimum.npy` và `*_log.txt` chỉ được đọc. Kết quả mới nằm trong `doptimum_transit.npy`, `dser_optimum.npy`, `dscreen_transit.npz`, `dopt_capacity.png` và `dopt_ser.png`.

**Mô hình** giống hệt `model.response_doppler`:
- trung bình Maxwell–Boltzmann 1D ở 290 K;
- probe và coupling ngược chiều; bỏ qua Doppler của các trường vi ba;
- biến thể vật lý: transit, cell 1 cm;
- các trường điều khiển và giới hạn như mục L-O (Δp = Δc = 0 cố định).

**Bộ đánh giá nhanh** (`dopt.gains_doppler_real`):
- L(v) = La + v·Lb là hàm affine theo v. Vì vậy trạng thái dừng của mọi lớp vận tốc được giải gộp trong một lượt, và hàm truyền tính từ phép tách trị riêng của Liouvillian thực (cơ sở Hermitian).
- [MATCH] Khớp `model.kE_f_doppler` tại 6 điểm tối ưu cũ (B = 5 MHz), sai khác tương đối tối đa 5.3e-13. Nhanh hơn 50–130 lần.
- [MATCH] Cơ sở thực khớp cơ sở phức tới 9e-12.
- Nelder–Mead chạy trên lưới vận tốc thưa: 455 lớp, sai số dung lượng ≤ 0.2 % tại các điểm tối ưu cũ. Mọi điểm ứng viên (điểm đầu và điểm cuối của mỗi lần chạy) được **tính lại trên lưới đầy đủ 1467 lớp**, và mọi con số dưới đây đều theo lưới đầy đủ.

**Tối ưu:** dùng quy tắc lồng nhau như L-O, gồm 3 vòng và bước chiếu cuối.
- Điểm khởi đầu ở vòng 0: 2 điểm tốt nhất của lần sàng lọc ngẫu nhiên có Doppler (2750 điểm), các điểm tối ưu không Doppler cùng thước đo ở cả ba B, và điểm tối ưu không Doppler của thước đo kia ở cùng B.
- Tổng cộng 198 lần chạy Nelder–Mead cho mỗi thước đo.

### Dung lượng C* (Mbit/s, E = 1 mV/m)

Mỗi ô ghi ba giá trị: tối ưu không Doppler / cùng điểm đó tính có Doppler / tối ưu lại có Doppler.

| B | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc |
|---|---|---|---|---|---|---|
| 1 MHz | 3.52 / 2.02 / **2.49** | 2.08 / 0.43 / **1.39** | 2.23 / 0.47 / **1.68** | 2.53 / 0.44 / **0.95** | 3.54 / 2.09 / **2.52** | 3.54 / 2.09 / **2.60** |
| 5 MHz | 12.62 / 4.79 / **6.14** | 5.17 / 0.58 / **1.91** | 5.17 / 0.58 / **1.91** | 3.17 / 0.31 / **1.20** | 13.31 / 4.75 / **6.19** | 13.31 / 4.75 / **6.20** |
| 20 MHz | 9.97 / 1.34 / **3.02** | 3.57 / 0.24 / **0.74** | 3.57 / 0.24 / **0.74** | 1.32 / 0.07 / **0.39** | 10.52 / 0.79 / **3.02** | 10.52 / 0.79 / **3.02** |

Cột giữa dùng điểm tối ưu của **đúng B đó**. Bảng L-D thì lấy điểm tốt nhất trong các điểm tối ưu của cả ba B, nên ở 20 MHz bảng L-D cho 4L = 1.75.

Các tỉ số sau khi tối ưu lại có Doppler:

| B | 5L/4L | 6La/5L | 6Lb/5L | 5Lc/4L | 6Lc/5Lc | 6 mức tốt nhất / ≤ 5 mức tốt nhất |
|---|---|---|---|---|---|---|
| 1 MHz | 0.56 | **1.207** | 0.68 | 1.012 | 1.032 | 1.032 |
| 5 MHz | 0.31 | 1.000 | 0.63 | 1.008 | 1.001 | 1.001 |
| 20 MHz | 0.24 | 1.000 | 0.53 | 1.000 | 1.000 | 1.000 |

**Kiểm tra lồng nhau** (`nestcheck`, B = 1 MHz): mỗi kiến trúc cha có thêm 24 điểm khởi đầu, gồm 12 điểm sàng lọc và 12 nhiễu ngẫu nhiên quanh điểm tối ưu của con (đã bỏ trường thêm).
- 5L: tốt nhất vẫn là 1.3942, có 15/24 lần chạy về trong 1 %. → **[INFO] 6La/5L = 1.21 là thật.**
- 5Lc: tốt nhất vẫn là 2.5196, nhưng chỉ 2/24 lần về trong 1 %, tức bề mặt gồ ghề. → 6Lc/5Lc = 1.03 có lẽ thật nhưng nhỏ. Điểm tối ưu của 6Lc ở chế độ khác hẳn (LO 0.79 MHz, so với 9.9 MHz của 5Lc).

### E_req cho 16-QAM, SER 1e-3 (dB(mV/m), thấp hơn là tốt hơn)

Mỗi ô ghi ba giá trị như bảng trên.

| B | 4L | 5L | 6La | 6Lb | 5Lc | 6Lc |
|---|---|---|---|---|---|---|
| 1 MHz | 7.84 / 12.74 / **11.03** | 14.24 / 20.23 / **16.85** | 12.20 / 18.60 / **15.78** | 11.06 / 22.07 / **18.06** | 7.71 / 12.31 / **10.91** | 7.69 / 12.16 / **10.89** |
| 5 MHz | 13.63 / 19.93 / **17.29** | 25.96 / 45.20 / **23.77** | 25.96 / 45.20 / **23.77** | 25.85 / 40.24 / **25.92** | 12.51 / 19.00 / **17.28** | 12.10 / 18.82 / **17.28** |
| 20 MHz | 32.28 / 38.84 / **33.41** | 43.01 / 49.65 / **41.19** | 43.01 / 49.65 / **41.19** | 42.21 / 44.10 / **40.35** | 32.10 / 38.91 / **33.41** | 31.96 / 38.99 / **33.41** |

Sau khi tối ưu lại có Doppler, so với 4L: 5L kém hơn +5.8 / +6.5 / +7.8 dB ở 1 / 5 / 20 MHz. Trước đây, khi chỉ tính Doppler tại điểm cũ, con số ở 5 MHz là +25.3 dB. Mức 6 so với kiến trúc tốt nhất có ≤ 5 mức: −0.01 / 0.00 / 0.00 dB.

**Kiểm tra chéo:** tính mô hình **không Doppler** tại 36 điểm tối ưu mới (2 thước đo × 3 B × 6 kiến trúc). Mọi trường hợp đều kém hơn điểm tối ưu không Doppler đã lưu. → [MATCH] các điểm tối ưu cũ không bị đánh giá sai. Ở 5 và 20 MHz, 5L, 6La và 6Lb có E_req tối ưu **thấp hơn khi có Doppler** (ví dụ 5L ở 5 MHz: 23.8 so với 26.0 dB). Đây là hiệu ứng vật lý: Doppler làm cell trong hơn (độ truyền ~0.68) và làm phẳng đáp ứng. Nó không phải lỗi tối ưu.

### Nhận xét (INFO)
- **Kết luận chính không đổi.** Thứ tự vẫn là 4L ≈ 5Lc ≈ 6Lc ≫ 5L ≈ 6La > 6Lb, và 5L (MC-RAQR) vẫn thua 4L.
- **Tối ưu lại có tác dụng lớn.** Dung lượng tăng 1.2–2.3 lần với 4L và 2.2–5.8 lần với 5L/6L, so với giữ nguyên điểm cũ. Mục L-D trước đây vì vậy quá bi quan, nhất là với 5L: 5L/4L thực tế là 0.24–0.56, không phải 0.12–0.21.
- **Điểm làm việc dịch đáng kể.** Ở 4L, LO tối ưu tăng lên 3.7–13 MHz và lệch tần tối ưu xấp xỉ bằng Rabi LO (|Δ_LO| ≈ Ω_LO). Trước đây LO chỉ khoảng 0.6 MHz và gần cộng hưởng. Các trường thêm của 5Lc/6Lc gần như tắt ở 5–20 MHz.
- **Lợi ích thật duy nhất của mức 6 có Doppler** là 6La/5L = 1.21 ở 1 MHz. 6La vẫn dưới 4L (1.68 so với 2.49 Mbit/s), và lợi ích này biến mất ở 5–20 MHz.
- **Giới hạn của mô hình:**
  - Δp và Δc vẫn cố định bằng 0;
  - độ dài cell chưa được tối ưu lại;
  - không xét cấu hình probe và coupling cùng chiều (xem L1 trong OPEN_ISSUES).


## L-N. Nhiễu đầy đủ và méo phi tuyến (`python -m ladder6.noise budget check opt sweep validate mc plot`), 2026-12-22

Mục này giải quyết L6. Các kết quả cũ (`ser_*`, `optimum_*`) chỉ được đọc, không bị sửa. Kết quả mới nằm trong các file `results/ladder6/noise_*` và các hình `noise_budget.png`, `ereq_noise_models.png`, `ser_vs_field_fullnoise.png`, `ereq_vs_linewidth.png`.

**Mô hình nhiễu** (tham số lớp D trong `params.py`, xem PARAMETER_REGISTRY). Mỗi nguồn nhiễu có một hàm truyền riêng tới đầu ra BCOD, tính bằng cùng đáp ứng tuyến tính (iω − L0)⁻¹ như κ_E:
- **Loại shot:** η = 0.8; nhiễu Johnson + TIA so với shot noise của LO quang 1 mW là 0.149; RIN của LO quang sau CMRR 25 dB là 0.054. Tổng cộng shot noise nhân 1.50 (+1.77 dB), như nhau cho mọi kiến trúc.
- **BBR:** trường nhiệt đẳng hướng ở 290 K, một thành phần cầu bằng 1/3; tính cho cả hai vuông pha, trên MỌI bước MW (LO, AUX, trường mặc áo). PSD trường là 6.8e-15 / 1.96e-13 / 1.72e-13 (V/m)²/Hz ở 6.945 / 37.37 / 34.93 GHz.
- **Nguồn MW:** AM và PM −140 dBc/Hz trên mọi trường vi ba.
- **Laser probe và coupling:**
  - tần số: Lorentz 10 kHz, độc lập, tác động lên Δp và Δc của nguyên tử, cộng pha do lệch đường ΔL = 0.1 m;
  - cường độ: RIN −140 dB/Hz, tác động lên Ωp và Ωc; với probe còn có số hạng trực tiếp và số hạng 1/Ωp của χ.
- **QPN:** ước lượng giới hạn lượng tử chuẩn (SQL) 2ħ²/(μ²N_at T2) với T2 = 1/γ_transit. Kết quả 2–6e-18 (V/m)²/Hz, thấp hơn BBR ở 6.9 GHz khoảng 35 dB, nên không đáng kể.

**Méo phi tuyến:** chuỗi Volterra bậc 2 của phương trình Lindblad, cộng số hạng bậc 2 của Beer–Lambert, với tín hiệu Gauss có PSD phẳng trên [0, B]. Méo được coi như nhiễu Gauss trong SINR sau MMSE. Mô hình này đã hội tụ theo số tông (40 → 500 tông lệch nhau < 2 %).

**Bốn mô hình:**
- shot: SNR_rule, tuyến tính, tức `ser.py`;
- full: mọi nguồn nhiễu, tuyến tính;
- shot_d: shot + méo;
- full_d: nhiễu đầy đủ + méo, là mô hình thực tế nhất.

Mỗi kiến trúc được tối ưu lại riêng cho từng mô hình, theo quy tắc lồng nhau và bước chiếu như L-O. Atoms at rest, biến thể vật lý (transit, cell 1 cm).

### Kiểm chứng
- [MATCH] κ_E của `noise.Point` khớp `ser.kE_fast` tại 18 điểm tối ưu SER: sai khác 3e-14.
- [MATCH] Độ lợi DC của các toán tử mới (Δp, Δc, Ωp, Ωc, MW cùng pha và vuông pha) khớp sai phân hữu hạn của trạng thái dừng: sai khác 8e-6. Độ lợi vuông pha ở DC bằng 0, đúng như lý thuyết (gauge).
- [MATCH] Méo Volterra khớp méo RK4 của `ser.py mc`: 6 kiến trúc × 8 mức trường, sai lệch ≤ 1.10×.
- [MATCH] SER 16-QAM dự đoán từ SINR (nhiễu + méo) khớp SER RK4 trong 1.85× khi SER > 3e-3.
- **Kiểm chứng RK4 tại mọi điểm tối ưu** (`validate`): chạy RK4 tại E_req rồi tính lại SINR với méo đo từ RK4. Điểm hợp lệ nếu SINR ≥ mục tiêu − 0.5 dB.
  - Ba điểm không hợp lệ (5L, 6La full_d ở 5 MHz; 6Lb shot_d ở 20 MHz) cùng sáu điểm của phép quét linewidth. Tại các điểm này méo bậc 2 bị triệt tiêu nhưng bậc cao lấn át: 5L có méo mô hình 0.03 nhưng RK4 cho 0.69 và SINR 3 dB.
  - Các điểm đó được tối ưu lại với giới hạn Rabi tín hiệu rms. Kết quả: mục tiêu không đạt được (SINR tối đa 13–15 dB).
- [MATCH] Monte Carlo RK4 tại các điểm tối ưu full_d (5 MHz) có cộng nhiễu màu: SER RK4 tại E_req là 1.2e-3 (4L, 5Lc, 6Lc) và 1.8e-3 (6Lb), công thức cho 1.0e-3. 5L/6La: SER tối thiểu 1.2e-2, công thức 1.5e-2.

### E_req cho 16-QAM, SER 1e-3 (mV/m; trong ngoặc: dB so với 4L; "—" = không đạt, kèm SINR tối đa)

| B | Kiến trúc | shot (cũ) | full | shot_d | **full_d** |
|---|---|---|---|---|---|
| 1 MHz | 4L | 2.47 | 4.50 | 2.56 | **6.27** |
| | 5L | 5.15 (+6.4) | 25.3 (+15.0) | 8.49 (+10.4) | **27.1 (+12.7)** |
| | 6La | 4.08 (+4.4) | 23.5 (+14.4) | 4.34 (+4.6) | **25.1 (+12.0)** |
| | 6Lb | 3.57 (+3.2) | 25.4 (+15.0) | 4.10 (+4.1) | **40.6 (+16.2)** |
| | 5Lc | 2.43 (−0.13) | 4.35 (−0.28) | 2.48 (−0.28) | **6.27 (0.00)** |
| | 6Lc | 2.42 (−0.15) | 4.34 (−0.30) | 2.46 (−0.33) | **6.27 (0.00)** |
| 5 MHz | 4L | 4.80 | 9.32 | 5.88 | **15.75** |
| | 5L | 19.9 (+12.3) | 27.0 (+9.2) | 37.7 (+16.2) | **— (15.3 dB)** |
| | 6La | 19.9 (+12.3) | 27.0 (+9.2) | 37.0 (+16.0) | **— (15.3 dB)** |
| | 6Lb | 19.6 (+12.2) | 86.8 (+19.4) | 19.8 (+10.5) | **145 (+19.3)** |
| | 5Lc | 4.22 (−1.12) | 9.10 (−0.21) | 4.93 (−1.53) | **15.74 (0.00)** |
| | 6Lc | 4.03 (−1.53) | 9.09 (−0.22) | 4.54 (−2.25) | **15.70 (−0.03)** |
| 20 MHz | mọi kiến trúc | 39.6–141 | 115–437 | — (8.4–13.5 dB) | **— (6.4–8.0 dB)** |

**Quét linewidth** (full_d, 5 MHz, đã kiểm chứng RK4), linewidth 0.1 / 1 / 10 / 100 kHz:
- 4L = 15.75 ở cả bốn mức;
- 5Lc 15.73–15.75; 6Lc 15.49–15.75 (mức 6 lợi tối đa −0.14 dB, ở 0.1 kHz);
- 6Lb — / — / 145 / 145;
- 5L, 6La: không đạt ở mọi linewidth.

### Nhận xét (INFO)
- **Nhiễu tần số laser là nguồn quyết định điểm làm việc.** Tại các điểm tối ưu cũ (lệch tần MW ≠ 0), linewidth 10 kHz làm E_req tăng tới 29 dB (17–29 dB, trừ 5L/6La ở 5 MHz: +2.7 dB vì điểm đó đã cộng hưởng). Khi tối ưu lại, 4L/5Lc/6Lc chuyển về Δ_LO ≈ 0. Tại đó độ nhạy bậc nhất với Δp/Δc triệt tiêu do đối xứng, nên E_req của chúng gần như không phụ thuộc linewidth. 6Lb và 5L/6La không có điểm đối xứng tương đương mà vẫn đủ nhạy.
- **Méo phi tuyến đã giới hạn nghiên cứu SER cũ.** Tại các điểm tối ưu của `ser.py`, SER RK4 tại E_req là 3.6e-2 (4L) và 0.23 (5L), không phải 1e-3. Bảng "shot" cũ vì vậy là giới hạn tuyến tính lý tưởng, không đạt được thực tế. Với mô hình shot_d, 4L cần 5.88 thay vì 4.80 mV/m ở 5 MHz.
- **Ở 20 MHz, không kiến trúc nào đạt 16-QAM với SER 1e-3**, kể cả khi chỉ có shot noise, vì méo chặn SINR ở 8–13.5 dB.
- **Thứ tự kiến trúc không đổi, và mức 6 vẫn không có lợi:** 4L ≈ 5Lc ≈ 6Lc ≫ 6La ≈ 5L > 6Lb (1 MHz). Ở 5 MHz, 5L/6La không đạt mục tiêu. Mức 6 so với kiến trúc tốt nhất có ≤ 5 mức: 0.00 dB (1 MHz), −0.03 dB (5 MHz).
- **BBR phụ thuộc kiến trúc** (lớn hơn khoảng 29 lần ở 35–37 GHz) và tăng theo số bước MW. Tuy vậy, tại các điểm tối ưu full_d, shot noise và chuỗi đọc vẫn chiếm khoảng 54–66 % nhiễu quy về đầu vào. Riêng 5L/6La ở 5 MHz bị nhiễu tần số laser chiếm 97 %.
- **Giới hạn:**
  - atoms at rest (chưa kết hợp với Doppler của L-DO);
  - quy ước shot 4Φ của SNR_rule có thể lạc quan 3 dB so với 2Φ của homodyne chuẩn (E là rms của bao), nhưng không ảnh hưởng thứ tự;
  - nhiễu laser trắng, hai laser độc lập;
  - méo chỉ mô hình tới bậc 2; bậc cao chỉ được kiểm bằng RK4 tại E_req;
  - giới hạn Rabi tín hiệu chỉ được thử ở mức 0.6× của điểm không hợp lệ (giảm thêm thì miền E càng hẹp).
