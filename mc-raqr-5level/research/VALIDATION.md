# VALIDATION — MC-RAQR (bậc thang 5 mức)

Chạy lại: `cd mc-raqr-5level/python && python -m mcraqr.run_figs` (~1 phút). Log đầy đủ ở `results/mcraqr/run_log.txt`, hình ở `results/mcraqr/`.
Lõi (`nlevel.py`, shared-core) đã qua 10/10 test.

Nhãn: MATCH · APPROXIMATE · MISMATCH · UNVERIFIABLE · BLOCKED · INFO (quan sát, không so với paper).

## M-C. Kiểm tra mô hình (eq. 6, 8, 9)

| Kiểm tra | Kết quả | Trạng thái |
|---|---|---|
| H là bậc thang \|1⟩–\|2⟩–\|3⟩–\|4⟩–\|5⟩ (không phải cấu trúc V của `sim_DualBand.m`), đường chéo đúng (6) | `ladder_hamiltonian`, H = H† | MATCH |
| ρ hợp lệ (50 điểm ngẫu nhiên) | Hermitian 1e-10, trace 2e-16, trị riêng nhỏ nhất 0, residual 1e-16 | MATCH |
| Ωz = 0: \|5⟩ tách ra, không phân rã → trạng thái dừng suy biến | sv ratio 3e-17, được gắn cờ | MATCH |
| Giới hạn 5 → 4 mức khi Ωz → 0⁺ | lệch tới 99% (không liên tục) | INFO (M4) |
| Như trên nhưng thêm phân rã Rydberg 2π·3 kHz | lệch 4e-7 (liên tục) | MATCH |
| Tốc độ hồi phục chậm nhất của L (mốc Fig. 7) | 416 Hz, 1.8 kHz | INFO (M4): đạt trạng thái dừng mất cỡ ms |

## M-B. Dạng đóng (10) và Appendix B

300 điểm ngẫu nhiên (Δ đến ±30 MHz, Ω đến 40 MHz):

| Biến thể eq. (53) | Sai số so với master equation | Trạng thái |
|---|---|---|
| In nguyên văn (Δs := Δx) | trung vị 1.4e-3, tối đa **600×** | MISMATCH |
| Sửa 4 số hạng bậc 7 (Δc⁴ → Δc⁵) | trung vị 1.2e-3, tối đa 23× | MISMATCH |
| Thêm: bỏ số hạng in lặp −64Δc²Δx²Ωa²Ωp², thêm số hạng thiếu +32Δc⁴Ωc²Ωp² | trung vị **1.9e-14**, tối đa 7e-10 | **MATCH** |

Cách xác định:
1. Khớp ρ21(Ωz) bằng hàm hữu tỉ bậc 2 theo Ωz².
2. Các hệ số ō1…ō6, o̲1, o̲2 (eq. 46–52) khớp tới 1e-12 → đúng nguyên văn.
3. Chỉ o̲3 sai. Nhận dạng o̲3 chính xác bằng bình phương tối thiểu trên 462 đơn thức bậc 8 (hệ số nguyên, độ lệch so với số nguyên 2e-5), rồi so từng số hạng với bản in.
4. Δs = Δx được xác nhận.
5. Quy ước: (10) = conj(ρ21 của lõi), tức ρ21 của paper là ⟨1|ρ|2⟩ (M3).

## M-R. Thông số laser (Sec. V-A)

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Ωp từ 3.8 µW, chùm 1.7 mm | 10 MHz | 2.89 MHz (đỉnh Gauss, μ12 = 4.50 e a0) / 2.05 (flat-top) / 1.66 (μ = 4.48/√3) | MISMATCH |
| μ12 cần để có 10 MHz | — | 15.6 e a0 (D2 của Cs tối đa ~4.5) | MISMATCH |
| kp L \|C\| (L = 10 cm) | — | 1791 | INFO (M5) |

## M-K. Fig. 7/8: \|κm\| theo Ωa, Ωy, Δa, B

Chỉ so được **hình dạng**. Tiền hệ số của (19) cần Fp, U0, Pl, Ae, η (không có). Mốc quét là giả định lớp D (PARAMETER_REGISTRY).

| Panel | Paper | Mô phỏng (pha LO tối ưu) | Trạng thái |
|---|---|---|---|
| Fig. 7 κ theo Ωa | một đỉnh ~6–7 MHz | một đỉnh tại 4.0 MHz | UNVERIFIABLE (hình dạng giống) |
| Fig. 7 κ theo Ωy | phẳng rồi giảm sau ~15 MHz | đỉnh 14 MHz, giảm mạnh sau ~20 MHz | UNVERIFIABLE (phần giảm giống) |
| Fig. 7 κ theo Δa | đỉnh 20–25 MHz | đỉnh 0.85 MHz | UNVERIFIABLE (khác) |
| Fig. 8 κ theo Ωa / Ωy / Δa | tăng đơn điệu / đỉnh 2.2 / giảm từ 0 | đỉnh 0.73 / đỉnh 1.63 / đỉnh 0.82 | UNVERIFIABLE |
| κ theo B | 4e9 → 0.4e9 (B = 1 → 100) | ∝ 1/√B | MATCH |
| κ_uniform/κ_non-uniform | 0.78 | √(B_nu/B_u), cần B_u/B_nu ≈ 1.6 | APPROXIMATE |

Khi dùng pha LO = 0 theo paper (φl = φ0 = 0), κ dao động mạnh, vì pha φp = kpL Re χ/2 cỡ hàng chục rad và thay đổi theo mọi tham số. Các đường trơn của paper ngầm định pha được khoá.

## M-W. Fig. 6: băng thông tức thời (đáp ứng tuyến tính của master equation)

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| RAQR thường (4 mức, LO 1–3 MHz) | ~700 kHz | 565–680 kHz | **APPROXIMATE** |
| 4 mức, Ω_LO = 0.5…10 MHz | — | dải phẳng 0.45–4.7 MHz | INFO |
| 5 mức, mốc Fig. 7 | 9.2 / 14.7 MHz | −3 dB đầu tiên 17.9 MHz; phẳng ±3 dB đến 3.5 MHz (có đỉnh +6 dB tại ~6 MHz, cộng hưởng hẹp ~16 MHz) | APPROXIMATE |
| 5 mức, 100 điểm làm việc | — | phẳng ±3 dB: trung vị 2.1, tối đa 10.3 MHz | INFO |
| 5 mức, mốc Fig. 8 (small) | — | ~8 kHz (các mode chậm bị kích thích) | INFO |
| Uniform và non-uniform MFC khác băng thông (9.2 vs 14.7) | khác | đáp ứng chuẩn hoá giống hệt (B chỉ nhân 1/√B) | **MISMATCH** (M6) |
| Câu chữ trong paper | 14.7 MHz / 21× (tóm tắt) vs >16 MHz / 28× (Sec. V-C) | — | MISMATCH nội bộ |

Kết luận vật lý: hệ 5 mức thực sự có đáp ứng rộng hơn hệ 4 mức với LO yếu, vì có các cộng hưởng của trạng thái mặc áo ở dải MHz. Tuy vậy:
- Băng thông phụ thuộc mạnh vào điểm làm việc.
- Đáp ứng không phẳng.
- Hệ 4 mức với LO mạnh (~5 MHz) cũng đạt khoảng 4.7 MHz.

## M-L. Fig. 5: Lemma 1 (Appendix A)

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| Sai số khi ΣPx ≪ Py | ~0 | 5e-5 % | MATCH |
| Sai số khi ΣPx ≈ Py | ~50 % | 28 % (ΣPx = Py), 51 % (ΣPx = 3Py) | APPROXIMATE (định nghĩa sai số không được nêu) |
| Sai số theo tốc độ lặp MFC: lớn dưới băng thông, ~0 phía trên | có | 0.05 % → 0.005 % khi vượt ~1 MHz | MATCH |
| Băng thông vạch trong Fig. 5(b) | ~0.6 MHz | trong khi Fig. 6 cho MC-RAQR 9.2/14.7 MHz | MISMATCH nội bộ (M7) |

## M-N. Fig. 9: dung lượng (28)

Một điểm hiệu chỉnh: 8 Mbps tại 0.5 MHz → SNR mỗi sóng mang 48.2 dB. Phần còn lại là dự đoán với SNR ∝ 1/B_i.

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| MC-RAQR tại 18 MHz | ~124 Mbps | 213 Mbps (cận lý tưởng 195; đỉnh đáp ứng cho > lý tưởng) | MISMATCH (phụ thuộc mô hình) |
| RAQR thường tại 18 MHz | ~48 Mbps, bão hoà | 99 Mbps (hiệu suất giảm dần: có) | MISMATCH mức, khớp xu hướng |
| Nhất quán Fig. 6 (−3.3 dB tại 18 MHz) với Fig. 9 | 124 Mbps | 175 Mbps | MISMATCH nội bộ |
| Máy thu RF cổ điển (thấp hơn 110×) | ~1 Mbps | thiếu Pc, βi, Ae, tiền hệ số κ | UNVERIFIABLE |

## M-S. Cảm biến: CRB (40)/(41), MUSIC (Fig. 10/11)

| | Paper | Mô phỏng | Trạng thái |
|---|---|---|---|
| (40), (41) so với FIM số (39), với i = 1..N, m = 1..M, α đã biết | — | sai khác 7e-16 | **MATCH** |
| Đánh chỉ số i = 0..N−1 (như eq. 1, 28) | — | CRB(θ) ×0.86, CRB(r) ×1.17 | INFO (M9) |
| α_k chưa biết (tham số phiền) | — | CRB(θ) ×1.83, CRB(r) ×1.75; không phụ thuộc gốc chỉ số | INFO (M9) |
| Fig. 10: RMSE AoA giảm theo M, có ngưỡng phân giải cho 4 mục tiêu cách nhau 3–4° | giảm mạnh tại M ~25–45 | ngưỡng tại M ≈ 24–32 (SNR 10…−10 dB) | APPROXIMATE |
| Fig. 10 mức tuyệt đối, tỉ lệ 461×/9× | — | cần SNR (tiền hệ số κ) | UNVERIFIABLE |
| Fig. 11: mơ hồ khoảng cách c/(2Δf), Δf = Bs/N | RMSE 0.3–1 m tới 16 MHz, mục tiêu ở 580–710 m | không mơ hồ chỉ khi Bs < 2.1 MHz. Tìm trong cửa sổ 500–800 m: RMSE ≈ 0.6 m tới 6 MHz, rồi ~110 m từ 8 MHz | **MISMATCH** (M8) |
| Độ phân giải c/(2B) tại 700 kHz | 214 m | 214 m | MATCH |
| Fig. 12 (CFO, nhiễu pha, lệch pha quang) | — | mô hình suy giảm không được mô tả đủ để tái tạo | BLOCKED |

## M-A. Đối chiếu ARC 3.10.2 (Alkali Rydberg Calculator) và chạy lại

Chạy: `python -m mcraqr.run_figs arc` (cần `pip install arc-alkali-rydberg-calculator`). Giá trị ARC là lớp C, ghi trong registry (`arc_*`). **Kết quả chính ở các mục trên không đổi**; ARC chỉ dùng cho biến thể "ARC".

**Tham số nguyên tử**

| | Paper | ARC | Trạng thái |
|---|---|---|---|
| f34 (47D5/2 → 48P3/2) | 6.945 GHz | 6.94517 GHz | MATCH |
| μ34 | 1863.5 e a0 | 1863.53 = σ, trạng thái stretched m 5/2 → 3/2 | MATCH |
| f45 (48P3/2 → 48S1/2) | 37.4 GHz | 37.3665 GHz | APPROXIMATE (làm tròn) |
| μ45 | 1275.23 e a0 | 1275.25 = σ, stretched m 3/2 → 1/2 | MATCH |
| γ2/2π | 5.2 MHz | 5.2227 MHz | MATCH |
| μ12 (paper không cho) | — | 3.1669 e a0 cho cùng chuỗi stretched; kpL\|C\| = 886 (giá trị repo 4.5022 cho 1791) | INFO |
| Phân rã 47D5/2, 48P3/2, 48S1/2 ở 290 K | bỏ qua (eq. 9) | 2π·3974, 1742, 2997 Hz | INFO |

Kết luận: paper dùng chuỗi stretched 6S m1/2 → 6P m3/2 → 47D m5/2 → 48P m3/2 → 48S m1/2, mọi trường phân cực σ+ (theo chiều hấp thụ).

**Công suất laser và Ωp, Ωc (M5)**

| | Paper | ARC | Trạng thái |
|---|---|---|---|
| Ωp từ 3.8 µW, Ωc từ 17 mW, đường kính 1/e² 1.7 mm | 10 / 5.04 MHz | 2.04 / 1.04 MHz: **cả hai thiếu cùng một hệ số 4.9** | MISMATCH |
| Bán kính 1/e² tái tạo đúng Ωp, Ωc in trong paper | w = 0.85 mm | probe 0.173 mm, coupling 0.175 mm | APPROXIMATE |

Hai giá trị độc lập cho cùng một bán kính chùm ~0.17 mm. Giải thích nhất quán: "1.7 mm" là lỗi in của 0.17 mm (bán kính). Ωp, Ωc in trong paper vì vậy tự nhất quán và được giữ.

**f_c = 3.4 GHz (M2):** không có chuyển tiếp lưỡng cực nào của 47D5/2, 48P3/2, 48S1/2 trong 2.4–4.4 GHz. f_c = 3.4 GHz không ứng với chuyển tiếp nào của mô hình, nên giả thuyết lỗi in (37.4 → 3.4) được củng cố.

**Chuyển tiếp lân cận bị mô hình bậc thang bỏ qua (mới, M13)**

| Trường | Phân cực | Chuyển tiếp gần nhất | Lệch | Dịch mức (ước lượng 2 mức) |
|---|---|---|---|---|
| AUX 6.945 GHz | σ+ lý tưởng | 47D5/2 → 45F7/2 | 24.8 GHz | 1.1 kHz tại Ωa = 12 MHz |
| AUX | thành phần σ− (tỉ lệ công suất p) | 48P3/2 → 47D3/2 | 0.68 GHz | 3.5 kHz × p |
| MFC/tín hiệu 37.37 GHz | σ+ lý tưởng | 48S1/2 → 47P3/2 | 2.84 GHz | 41 kHz tại Ωy = 40 MHz |
| MFC/tín hiệu | thành phần σ− | **48P3/2 → 49S1/2** | **0.20 GHz** | **1.9 MHz × p** tại 40 MHz |

Với phân cực lý tưởng và bơm quang hoàn toàn vào trạng thái stretched, chuỗi 5 mức gần như kín. Nếu phân cực không thuần, chuyển tiếp 48P3/2 → 49S1/2 (cách 202 MHz) gây dịch mức cỡ MHz.

**Chạy lại với phân rã Rydberg thật (ARC, 290 K)**

| | Mô hình eq. (9) | Có phân rã ARC | Ghi chú |
|---|---|---|---|
| (10) đã sửa so với master equation | chính xác (1e-14) | trung vị 5.2e-2, phân vị 90% 0.76, max 1.0 | dạng đóng không phân rã chỉ là xấp xỉ ở một số vùng tham số |
| Băng thông 4 mức, LO 1 / 3 MHz | 565 / 680 kHz | 565 / 683 kHz | không đổi |
| 5 mức, mốc large | −3 dB đầu tiên 17.9 MHz, phẳng 3.54 MHz | 17.9 / 3.54 MHz | không đổi |
| 5 mức, mốc small | 8 kHz | 10 kHz | các mode chậm vẫn quyết định: băng thông cỡ kHz ngay cả khi có phân rã |
| 5 mức, pha LO của paper, μ12 ARC | 0.60 MHz | 0.55 MHz | |
| 100 điểm làm việc | −3 dB: trung vị 8.3, max 17.9; phẳng: 2.1 / 10.3 MHz | 8.3 / 18.8; 2.1 / 10.3 MHz | không đổi |
| Kênh phân rã: về \|1⟩ hay xuống mức kề | — | biên độ lệch 12 %, băng thông 17.89 vs 17.94 MHz | dạng đáp ứng gần như không đổi |
| argmax κ theo Ωa, Ωy, Δa (Fig. 7) | 3.96, 14.0, 1.23 MHz | như cũ | UNVERIFIABLE như trước |
| \|κ\| tại argmax | 1 | 0.17–0.25 | xem dòng dưới |
| Vì sao κ giảm 4 lần | — | dρ21/dΩ không đổi. Im ρ21 dịch từ −2.88e-3 sang −4.41e-3, và exp(−kpL\|C\|·Δ/2) = 0.26 | L = 10 cm làm đầu ra nhạy theo hàm mũ với hiệu ứng cỡ kHz (M5) |
| Tỉ lệ dân số Rydberg ρ33+ρ44+ρ55, mốc large | 0.79 | 0.79 | dân số Rydberg rất lớn (không có mất mát do transit) |

**ARC giúp được gì:** xác định được quy ước dipole (chuỗi stretched σ+); μ12 nhất quán thay cho giá trị repo; Ωp, Ωc được giải thích; giả thuyết lỗi in của f_c được củng cố; định lượng được sai số của (10) khi có phân rã thật.
**ARC không thay đổi:** băng thông, vị trí đỉnh κ, và các MISMATCH cấu trúc (M6, M7, M8).

## Tóm tắt

- **MATCH (9):** hợp lệ của ρ; phát hiện suy biến; giới hạn 4 mức khi có phân rã; (10) sau khi sửa (53); κ ∝ 1/√B; Fig. 5 ở hai đầu; CRB (40)/(41); độ phân giải 214 m.
- **APPROXIMATE / chỉ khớp xu hướng:** băng thông RAQR thường ~0.7 MHz; băng thông 5 mức cỡ MHz; Fig. 5(a) ở ΣPx ≈ Py; ngưỡng M của Fig. 10; hình dạng κ theo Ωa và Ωy (Fig. 7).
- **MISMATCH:** eq. (53) in sai; Ωp từ công suất laser; uniform vs non-uniform MFC; Fig. 6 vs Fig. 5(b); Fig. 6 vs Fig. 9; mức dung lượng; mơ hồ khoảng cách ở Fig. 11.
- **ARC (M-A):** μ34, μ45, f34, γ2 MATCH; Ωp/Ωc lệch cùng hệ số 4.9, giải thích được bằng bán kính chùm 0.17 mm; phân rã thật không đổi băng thông nhưng giảm κ 4 lần qua độ hấp thụ tĩnh.
- **UNVERIFIABLE / BLOCKED:** giá trị tuyệt đối của κ (~1e9); Fig. 7/8 khi thiếu mốc; máy thu RF cổ điển; RMSE tuyệt đối; Fig. 12.

## M-F. Hướng fit tham số theo paper (`run_figs fit`, log `results/mcraqr/fit_log.txt`)

Người dùng đồng ý làm hướng này ngày 2026-12-11. Chỉ fit tham số paper không in (loại D) và đường kính chùm. Các tham số in khác giữ nguyên. Mô hình là mô hình của paper: eq. (9), chỉ có γ2, pha LO quang φ_l = 0 như in. Mỗi giá trị fit được thử trên số liệu không dùng khi fit (OOS).

| Mục | Mục tiêu (paper) | Kết quả | Trạng thái |
|---|---|---|---|
| F1 đường kính chùm 1/e² (2 mục tiêu, 1 tham số, dipole ARC) | Ωp = 10, Ωc = 5.04 MHz từ 3.8 µW / 17 mW | 0.348 mm → 9.95 / 5.07 MHz (sai 0.5 %) | **MATCH**: hai mục tiêu nhất quán với một chùm 0.35 mm (paper in 1.7 mm, gấp 4.9×) |
| F2 Δc, Δx (loại D) theo 6 đặc trưng hình dạng của Fig. 7/8, lưới ±30 MHz + Nelder–Mead | đỉnh κ theo Ωa 6–7, Ωy phẳng tới ~15, Δa 20–25 MHz (Fig. 7); Ωa tăng đơn điệu, Ωy đỉnh 2.2, Δa giảm từ 0 (Fig. 8) | Δc/2π = 19.56 MHz, Δx/2π = 22.89 MHz; 5/6 đặc trưng khớp (Ωa 6.20, Δa 20.07, 1.80, 2.15, 0.00); Ωy chỉ phẳng tới 10.2 (cần 15). Hàm chi phí 2.33 → 0.12 | **APPROXIMATE** (5/6) |
| OOS: băng thông 3 dB Fig. 6 tại mốc Fig. 7 với Δ fit | 9.2 / 14.7 MHz | 0.01 MHz | **MISMATCH** |
| OOS: dung lượng MC-RAQR tại 18 MHz (Fig. 9) | ~124 Mbps | 34 Mbps | **MISMATCH** |
| F3 Ω_LO của máy 4 mức thường (loại D) theo Fig. 9 (48 Mbps tại 18 MHz) | — | không LO nào trong 0.1–20 MHz đạt: 98–157 Mbps (Δc = 0), 157–310 (Δc fit) | **MISMATCH** |

Kết luận: fit sửa được chỗ lệch do thiếu tham số (kích thước chùm; vị trí đỉnh của Fig. 7/8). Nhưng bộ Δ làm khớp Fig. 7/8 lại phá Fig. 6 và Fig. 9. Không có bộ tham số loại D nào khớp đồng thời các hình. Cùng với M6, M7 và Fig. 6 vs Fig. 9, đây thêm một dấu hiệu các hình của paper không cùng một bộ tham số. Bộ fit được lưu ở `results/mcraqr/fit_params.npy` cho ladder-6level (bộ "fit_mc").
