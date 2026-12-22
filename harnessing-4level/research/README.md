# harnessing-4level — tái tạo "Harnessing Rydberg Atomic Receivers" (Chen et al., IEEE TWC 2026)

Branch `harnessing-4level` (worktree `harnessing-4level`). Không commit, không sửa file gốc; chỉ **thêm** file.
Lõi vật lý được import trực tiếp từ `../shared-core/python/utils/nlevel.py`, không copy (xem `python/harnessing/__init__.py`, có thể đổi đường dẫn bằng biến môi trường `RYDBERG_SHARED_CORE`).

## File

| File | Nội dung |
|---|---|
| `python/harnessing/__init__.py` | nạp lõi shared-core |
| `python/harnessing/params.py` | registry tham số A/B/C/D (nguồn duy nhất) |
| `python/harnessing/model.py` | mô hình 4 mức, công thức giải tích, nhiễu, SNR, MI, SER |
| `python/harnessing/run_figs.py` | tái tạo Fig. 3, 4, 6, 7, 8 (và 5), 9, 10; in dòng `[STATUS] paper vs sim`; phần `arc` đối chiếu với ARC |
| `results/harnessing/*.png` | hình kết quả |
| `research/*.md` | 4 tài liệu |

## Chạy

```bash
cd harnessing-4level/python
python -m harnessing.run_figs                 # tất cả (~vài phút)
python -m harnessing.run_figs core fig6 snr   # chọn phần
python -m harnessing.run_figs arc             # đối chiếu ARC (cần pip install arc-alkali-rydberg-calculator)
```
Cần Python 3.10+, numpy, scipy, matplotlib. Không cần MATLAB; máy này không có MATLAB nên không chạy phần MATLAB của repo.

Các hàm repo gốc được dùng lại: logic `getSteadySolution` (qua lõi đã kiểm chứng với bản port, T1), cấu trúc phổ EIT-AT của `getEITATSpectrum`/`sim_EIT_AT`, và ý tưởng đáp ứng nhiễu loạn của `getPerturbationTransferFunctions` (κ = đạo hàm số của P_out). Các mô hình nhiễu của paper (BBR/NEF, QPN, PSN, TN) **khác** `sim_noise.m` của repo, nên được viết mới theo eq. (36)–(44).

## Giải thích

**1. Hiện tượng.** Hệ bậc thang Cs 6S→6P (probe 852 nm) →47D (coupling 510 nm) →48P (RF 6.9 GHz).
- Khi chỉ có probe và coupling, EIT tạo cửa sổ trong suốt.
- Trường RF tách cửa sổ thành hai đỉnh Autler–Townes, cách nhau Ω_RF (Fig. 3).
- Paper chia hai chế độ:
  - **LO-free:** Ω_RF đủ lớn, đo trực tiếp độ tách. Chất lượng phụ thuộc R = Ω_RF/Γ_FWHM.
  - **LO-dressed:** thêm LO mạnh, tín hiệu nhỏ dịch điểm làm việc. Độ dốc κ = dP_out/dΩ đóng vai trò "hệ số khuếch đại" (Fig. 6, 7).

**2. Công thức.**
- Master equation Lindblad eq. (6)–(7) → ρ21 → χ = −(2N0μ12²/(ε0ħΩp))ρ21 → P_out = P_in exp(−kp L Im χ).
- Trong giới hạn γ3 = γ4 = 0, ρ21 có dạng đóng eq. (27).
- Hàm Λ(a,b) = b²/(b²+a²) mô tả hình dạng cửa sổ. Điểm uốn của Λ cho Ω_LO,opt = Γ/√3 (eq. 79).
- Nhiễu: BBR/NEF (36)–(38), QPN/SQL (40)–(41), shot noise PD (42)–(43), nhiệt (44).
- SNR: (46)–(52). MI: (59)–(60). SER: PAM/QAM chuẩn.

**3. Tham số.** Toàn bộ nằm ở `params.py` và PARAMETER_REGISTRY.md.
- Tham số lớp A lấy nguyên văn từ Sec. IV-B và V-A.
- Phần thiếu (N_atoms, T2, F_conv…) là lớp D, có lý do và phân tích độ nhạy.

**4. Cài đặt.**
- `model.operators` dựng H, Lindblad bằng `nl.ladder_hamiltonian`, `nl.decay_op`.
- `nl.steady_state` thay một hàng bằng điều kiện trace và kiểm tra suy biến.
- κ: đạo hàm số trung tâm của P_out theo Ω_RF, so với κ giải tích.
- Harmonic: tính ở chế độ tựa tĩnh. Bao hình chính xác của LO + RF lệch tần Δf là |Ω_LO + Ω_RF e^{jθ}|, θ quét một chu kỳ, rồi lấy FFT.

**5. Ý nghĩa đầu ra.**
- Fig. 3/4: vị trí đỉnh AT.
- Fig. 6: P_out, κ, harmonic theo Ω.
- Fig. 7: dải động.
- Fig. 8: SNR theo khoảng cách (Friis, P_Tx = 1 W).
- Fig. 9/10: MI, SER theo P_Rx.

**6. Cách kiểm chứng.**
- eq. (27) được so với master equation (sai số 1e-13).
- Lõi qua 10 test.
- Mỗi kết luận trong VALIDATION.md có giá trị paper, giá trị mô phỏng và nhãn.

## Kết luận nhanh

Phần **vật lý nguyên tử** tái tạo tốt: đỉnh AT, Γ/√3, eq. (27), độ dốc các đường SNR.

Phần **định lượng ở mức hệ thống** không tái tạo được từ tham số và công thức in trong paper:
- mức tuyệt đối của LO-dressed SNR/MI/SER;
- Ω_LO theo QuTiP 4.67 MHz;
- độ dốc LO-free khi R ≫ 1.

Nguyên nhân đã khoanh vùng: hệ số mũ α ≈ 18 so với ≈ 1.7 ngầm định trong hình; các công thức nhiễu không nhất quán thứ nguyên; Fig. 8 và Fig. 10 mâu thuẫn nhau. Chi tiết ở OPEN_ISSUES H3–H8.

**Đối chiếu ARC (VALIDATION mục 9):**
- Tham số nguyên tử của paper đúng (chuỗi phân cực π), Ωp khớp công suất laser trong 6–8 %.
- Dữ liệu nguyên tử không phải nguyên nhân của H3 và H6.
- Số liệu blockade sai, và giả định nguyên tử độc lập không tự nhất quán (H9).

**Hướng fit tham số (VALIDATION mục 10, OPEN_ISSUES H12, `run_figs fit`):** không làm Harnessing khớp paper.
- Fit độ sâu quang theo Fig. 6(a) cho α = 3.36 (thay cho 17.8), nhưng vẫn lệch 2× ở một trong hai điểm.
- Fig. 4 và Fig. 6(a) đòi hai Ωp khác nhau (3.8 và ≥ 8.7 MHz).
- Không lựa chọn tự do nào của mô hình nhiễu sửa được khoảng ~95 dB của eq. (52).
