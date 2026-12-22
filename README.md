# Máy thu Rydberg bậc thang: 4, 5 và 6 mức

Mô phỏng và so sánh các máy thu nguyên tử Rydberg (Cs) kiểu bậc thang trên **cùng một bộ tham số vật lý**. Mỗi kiến trúc được tối ưu riêng các trường vi ba của nó.

Gồm hai phần tái tạo paper và một nghiên cứu thiết kế:
- **4 mức:** "Harnessing Rydberg Atomic Receivers" (Chen et al., IEEE TWC 2026).
- **5 mức:** "Multi-Carrier Rydberg Atomic Quantum Receivers", MC-RAQR (Wang et al., IEEE JSAC 2026).
- **6 mức:** nghiên cứu xem thêm mức thứ 6 vào thang có cải thiện được máy thu không.

## Kết quả chính

- **Thu một băng, mức thứ 6 không mang lại cải thiện có ý nghĩa.** Dung lượng "6 mức tốt nhất / ≤ 5 mức tốt nhất" = 1.000 ở cả 4 bộ tham số, 1.000–1.032 khi có Doppler. Khi tính đủ nhiễu, chênh lệch là 0.00 đến −0.03 dB.
- **Khi cả hai được tối ưu, MC-RAQR 5 mức thua 4 mức.** Tỉ số dung lượng 5L/4L = 0.24–0.91. Khi tính đủ nhiễu, 5L cần trường mạnh hơn 12.7 dB ở 1 MHz và không đạt mục tiêu ở 5 MHz.
- **Kiến trúc tốt nhất là 4 mức + một trường dressing 48P–48S.** Lợi +0.5–5.5 % (tới +22 % với một bộ fit); lợi ích này gần như mất khi có Doppler và nhiễu đầy đủ.
- **Thu hai băng trong một cell 6 mức không lợi về dung lượng.** Mỗi băng chỉ còn 22–36 % so với máy 4 mức riêng.
- **Khi tính đủ nhiễu, độ bền với nhiễu tần số laser quyết định thứ hạng.** 4L không nhạy với độ rộng vạch laser từ 0.1 đến 100 kHz; 5L thì rất nhạy.

Mục tiêu SER là 16-QAM với SER = 10⁻³. Số liệu chi tiết và các bước kiểm chứng nằm trong `*/research/VALIDATION.md`.

## Cấu trúc

| Thư mục | Nội dung |
|---|---|
| `shared-core/python/utils/` | lõi Lindblad N mức (`nlevel.py`) và dữ liệu nguyên tử Cs từ ARC (`arc_cs.py`) |
| `harnessing-4level/` | tái tạo paper 4 mức: code `python/harnessing/`, kết quả `results/harnessing/` |
| `mc-raqr-5level/` | tái tạo MC-RAQR 5 mức: code `python/mcraqr/`, kết quả `results/mcraqr/` |
| `ladder-6level/` | nghiên cứu 6 mức: code `python/ladder6/`, kết quả `results/ladder6/` (log, dữ liệu `.npy/.npz`, hình) |
| `*/research/` | tài liệu: `README` (mô hình), `PARAMETER_REGISTRY` (tham số và nguồn), `VALIDATION` (kết quả và kiểm chứng), `OPEN_ISSUES` |

Các gói tìm `shared-core` qua đường dẫn tương đối, nên cần giữ nguyên cấu trúc thư mục. Nếu đặt `shared-core` ở chỗ khác, đặt biến `RYDBERG_SHARED_CORE=<đường dẫn tới shared-core/python>`.

## Cài đặt

```bash
pip install -r requirements.txt     # Python 3.10+; ARC chỉ cần cho các bước đối chiếu ARC
```

## Chạy

Mỗi lệnh ghi hình và dữ liệu vào thư mục `results/` của phần tương ứng, và in log ra màn hình.

```bash
# 4 mức
cd harnessing-4level/python
python -m harnessing.run_figs                 # mọi hình, vài phút
python -m harnessing.run_figs arc fit         # đối chiếu ARC, fit theo paper

# 5 mức
cd mc-raqr-5level/python
python -m mcraqr.run_figs                     # ~1 phút
python -m mcraqr.run_figs arc fit

# 6 mức (chạy theo thứ tự; mỗi bước đọc kết quả của bước trước trong results/ladder6/)
cd ladder-6level/python
python -m ladder6.design levels check screen compare     # ~15 phút
python -m ladder6.design refine refine_paperlike         # ~25 phút
python -m ladder6.design doppler dualband                # ~55 phút
python -m ladder6.design fitsets nestfix                 # ~40 phút, cần fit_params.npy của hai phần trên
python -m ladder6.ser opt mc doppler plot                # SER / BER
python -m ladder6.dopt verify screen refine nestcheck ser report   # tối ưu lại có Doppler, ~4 giờ
python -m ladder6.noise budget check opt sweep validate mc plot    # nhiễu đầy đủ + méo + kiểm RK4
```

Mọi kết quả đã chạy sẵn đều nằm trong `results/`, nên có thể chạy từng bước riêng lẻ (ví dụ chỉ `ladder6.noise plot`).
