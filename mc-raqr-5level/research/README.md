# mc-raqr-5level — tái tạo "Multi-Carrier Rydberg Atomic Quantum Receivers" (Wang et al., IEEE JSAC 2026)

Branch `mc-raqr-5level` (worktree `mc-raqr-5level`). Không commit; chỉ **thêm** file, không file gốc nào bị sửa.
Lõi N mức được import theo đường dẫn từ `../shared-core/python/utils/nlevel.py`, không copy (xem `python/mcraqr/__init__.py`, có thể đổi đường dẫn bằng biến môi trường `RYDBERG_SHARED_CORE`).

## File

| File | Nội dung |
|---|---|
| `python/mcraqr/params.py` | registry tham số A/B/C/D |
| `python/mcraqr/model.py` | H 5 mức (6), Lindblad (9), dạng đóng (10) + Appendix B (in nguyên văn / đã sửa), χ, đọc BCOD, κ, hàm truyền, Lemma 1, dung lượng, MUSIC, FIM/CRB |
| `python/mcraqr/run_figs.py` | `check eq10 rabi kappa bw lemma1 capacity crb aoa range arc`; in dòng `[STATUS]`. Phần `arc` đối chiếu với ARC (cần `pip install arc-alkali-rydberg-calculator`) |
| `results/mcraqr/` | hình + `run_log.txt` |
| `research/*.md` | 4 tài liệu |

```bash
cd mc-raqr-5level/python
python -m mcraqr.run_figs            # ~1 phút
python -m mcraqr.run_figs arc        # đối chiếu ARC, ~10 s
```

## Giải thích

**1. Hiện tượng.** Thang Cs gồm 6S1/2 → 6P3/2 (probe) → 47D5/2 (coupling) → 48P3/2 (AUX, 6.945 GHz) → 48S1/2 (MFC + tín hiệu đa sóng mang, 37.4 GHz).
- Trường AUX "mặc áo" cho mức Rydberg, tạo thêm cộng hưởng. Tín hiệu đi vào qua biên độ tổng Ωz(t) = Ωy + (1/√B)Σ Ωx,i cos(2πΔf_i t + Δφ_i) (Lemma 1).
- Mỗi sóng mang phách với vạch comb gần nhất, tạo một IF thấp. Nguyên tử biến dao động của Ωz thành dao động của ρ21, tức của χ và của pha/biên độ probe. BCOD đọc ra tín hiệu điện.

**2. Công thức.**
- Master equation (8) với H (6) và D(ρ) (9) (chỉ có phân rã γ2) → ρ21 dừng, dạng đóng (10).
- χ = Cρ21, trường probe (11), đầu ra BCOD (13).
- Tuyến tính hoá quanh Ωy cho κ (19).
- Nhiễu (20)–(22), SNR (26)–(27), dung lượng (28).
- Cảm biến (30)–(37) bằng MUSIC. FIM (39) → CRB (40), (41).

**3. Tham số.** Xem `params.py` / PARAMETER_REGISTRY.md.
- Lớp A lấy từ Sec. V-A, V-D.
- Lớp D gồm: Δc = Δx = 0, các mốc quét κ, d = λ/2, J, SNR.

**4. Cài đặt.**
- Steady state: `nl.steady_state` (thay một hàng bằng điều kiện trace, kiểm tra suy biến bằng SVD).
- κ và băng thông: đáp ứng tuyến tính chính xác `nl.am_gain` (X(ω) = (iω − L0)⁻¹ vec(−i[V, ρ0])), không dùng sai phân số. Tổ hợp theo cầu phương của BCOD: δv ∝ −δImχ·cos D + δReχ·sin D.
- Appendix B được kiểm chứng bằng cách khớp hàm hữu tỉ và nhận dạng đa thức chính xác.
- CRB: FIM tính trực tiếp, có tuỳ chọn gốc chỉ số và α chưa biết.

**5. Ý nghĩa đầu ra.**
- `eq10_vs_master_equation.png`: lỗi của (53).
- `fig6_bandwidth.png`: hàm truyền và công suất chuẩn hoá.
- `fig7/8_kappa_*.png`: hình dạng κ.
- `fig5_lemma1_error.png`, `fig9_capacity.png`, `fig10_aoa_rmse.png`, `fig11_range_rmse.png`.

**6. Kiểm chứng.**
- (10) sau khi sửa khớp master equation tới 1e-14.
- (40)/(41) khớp FIM số tới 1e-15.
- Giới hạn 4 mức được phục hồi khi thêm phân rã Rydberg.
- Băng thông của RAQR 4 mức (~0.6–0.7 MHz) khớp con số ~700 kHz của paper.

## Kết luận nhanh

Phần **vật lý** của MC-RAQR tái tạo được:
- Mô hình 5 mức và dạng đóng (10), sau khi sửa 3 loại lỗi in trong (53).
- Băng thông 4 mức ~700 kHz.
- Hệ 5 mức có đáp ứng tới vài–10+ MHz tại một số điểm làm việc.
- Toán CRB.

Phần **hệ thống** không tái tạo được nguyên văn:
- Giá trị tuyệt đối của κ, dung lượng và RMSE (thiếu tham số).
- Sự khác biệt uniform/non-uniform MFC (mâu thuẫn với chính mô hình (15)–(19)).
- Fig. 11 (mơ hồ khoảng cách).

**Đối chiếu ARC (VALIDATION M-A):**
- Dipole của paper là dipole của chuỗi stretched σ+.
- Ωp, Ωc in trong paper tự nhất quán nếu bán kính chùm là 0.17 mm, không phải 1.7 mm.
- Phân rã Rydberg thật không đổi băng thông, nhưng giảm κ 4 lần qua độ hấp thụ tĩnh.

**Hướng fit tham số (VALIDATION M-F, `run_figs fit`):**
- Đường kính chùm 0.35 mm làm Ωp, Ωc khớp công suất laser (0.5 %).
- Δc = 19.6, Δx = 22.9 MHz khớp 5/6 hình dạng Fig. 7/8, nhưng thất bại ngoài mẫu (Fig. 6: 10 kHz; Fig. 9: 34 so với 124 Mbps).
- Mức "thường" 48 Mbps ở Fig. 9 không LO nào đạt được.

Chi tiết ở VALIDATION.md và OPEN_ISSUES.md (M1–M14).
