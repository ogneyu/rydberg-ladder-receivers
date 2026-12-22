# VALIDATION — shared-core

Chạy lệnh `python -m utils.tests.test_nlevel_core` (thư mục `python/`). Kết quả: **11/11 PASS** (2026-12-11; T11 tự bỏ qua nếu máy không có ARC).

| Test | Nội dung | Kết quả | Kết luận |
|---|---|---|---|
| T1 | Lõi tổng quát so với port nguyên văn `getSteadySolution.m` (cấu hình Normal, 5 giá trị E_RF × 6 giá trị Δc) | sai lệch tương đối max 1.4e-13 | Tái tạo đúng solver 4 mức gốc |
| T2 | Lõi so với `transient_quantum._init_steady_state` (Normal + Transit, 3 lớp vận tốc Doppler) | lệch tuyệt đối max 4.1e-6; residual lõi 8.7e-17, bản port Python 4.9e-11 | Khớp. Phần lệch do bản port giải normal equations (cond ~1e17); lõi chính xác hơn |
| T2b | Cấu hình Transit: port `getSteadySolution.m` so với mô hình transit vật lý | ρ₂₁ lệch 97% | Lỗi có sẵn trong repo gốc, xem OPEN_ISSUES #1 |
| T3 | 60 hệ bậc thang ngẫu nhiên, N = 2..6 | Hermitian 8e-15, trace 2e-16, trị riêng min 0, residual 3e-16 | ρ hợp lệ vật lý |
| T4 | Hệ 2 mức so với nghiệm giải tích | sai số 6e-17 | Đúng |
| T5 | EIT 4 mức, probe yếu (Ωp = 2π·1 Hz), so với eq. (8) Harnessing đã sửa dấu | sai số 1e-13 | Đúng. Eq. (8) in trong paper sai dấu (lệch 5% ngoài cộng hưởng), xem OPEN_ISSUES #2 |
| T6 | Hệ 5 mức với Ω₄₅ = 0 (thêm phân rã rất nhỏ cho |5⟩) so với hệ 4 mức | sai số 7e-16 | Mô hình mở rộng quay về đúng mô hình 4 mức |
| T7 | Mức |4⟩ cô lập, không phân rã | phát hiện suy biến (tỉ số kỳ dị 4e-18) | Solver cảnh báo khi steady state không duy nhất |
| T8 | Đáp ứng tuyến tính tại ω = 0 so với sai phân hữu hạn của steady state | sai số tương đối 6e-8 | Đúng |
| T9 | Đáp ứng tuyến tính tại 50 kHz, 300 kHz, 1.5 MHz so với RK4 miền thời gian (biên độ 1e-3·Ω_LO, lắng 600 µs, lock-in) | sai số tương đối 1e-8 | Hàm truyền khớp với động lực học thực |
| T10 | Quy ước MATLAB: `tfI(0)/2 = dρ₂₁/dΩ` | 0 | Khớp quy ước `getPerturbationTransferFunctions.m` |
| T11 | `arc_cs.py`: thời gian sống 6P3/2 và dipole rút gọn D2 so với Steck (Cesium D Line Data); Rabi ↔ bán kính chùm | 3e-5; 5e-7; 1e-16 | Hàm ARC dùng chung đáng tin; kiểm chéo thêm C6(Rb 60S) = −138.9 GHz µm⁶ (tài liệu ~135–140) |

Phân biệt:
- **Code chạy được:** đã chứng minh qua T1–T11.
- **Đúng vật lý:** T3–T6 và T8–T9 kiểm tra bất biến và giới hạn độc lập với repo gốc.
