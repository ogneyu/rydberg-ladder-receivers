# OPEN_ISSUES — shared-core

## #1 (repo gốc, mức độ thấp) `getSteadySolution.m` sai khi transit γ > 0
- **File:** `matlab/getSteadySolution.m`, hàm `getA`.
- **Hiện tượng:** γ được cộng vào `Gamma` (mọi mức đều phân rã) nhưng không có số hạng tái lấp đầy |1⟩ (dòng `b(1)=gamma` bị comment). Hệ mất bảo toàn trace. Sau đó SVD với `largeNumber` ép Tr = 1, cho nghiệm bình phương tối thiểu không phải steady state.
- **Số liệu** (cấu hình Transit, E = A_LO = 0.5 V/m): MATLAB ρ₂₁ = −5.13e-3 i, mô hình transit đúng ρ₂₁ = −1.63e-1 i (lệch 97%).
- **Ảnh hưởng hiện tại:** không có. Mọi chỗ gọi `getSteadySolution` với cấu hình `"Transit"` đều đã bị comment (`sim_EIT_AT.m:39`, `study_Doppler_transientResponse.m:45`, `wfsims/sim_singleCarrier_Doppler.m:51`). Các file `getSteadySolutionWithDoppler.m`, `getAnalyticalSteadyStateWithDoppler.m`, `transientQuantumSimulation.m` đều có số hạng tái lấp đầy, tức là đúng.
- **Đề xuất:** chỉ dùng `getSteadySolution` khi γ = 0. Lõi mới xử lý đúng cả hai trường hợp.

## #2 (paper Harnessing) eq. (8), (66), (67): sai dấu trong phân số liên tục
- Từ (64b) ta có ρ₄₁ = −i(Ω_RF/2)ρ₃₁/(γ₄₁ − iΔ₄). Thay vào (64a) được số hạng **−**(Ω_RF/2)²ρ₃₁/(…) ở vế phải. Chuyển sang vế trái thành **+**. Paper giữ dấu −, và lặp lại lỗi tương tự ở tầng ngoài.
- **Đúng:** `ρ21 = −i(Ωp/2) / (γ21 − iΔp + (Ωc/2)² / (γ31 − i(Δp+Δc) + (Ω_RF/2)² / (γ41 − i(Δp+Δc+Δ_RF))))`
- Tại cộng hưởng hoàn toàn hai lỗi dấu triệt tiêu nhau, nên kết quả trùng. Khi lệch cộng hưởng, công thức in trong paper sai tới 5% (T5b).

## #3 (repo gốc, rất nhỏ) độ chính xác steady state trong `transient_quantum.py`
- `_init_steady_state` giải `(AᴴA + uuᵀ)x = …` (normal equations), cond ~1e17 với lớp vận tốc Doppler, nên sai số tới ~4e-6 (T2).
- Chỉ dùng làm điều kiện đầu cho RK4 (phần dư tắt dần theo thời gian), ảnh hưởng không đáng kể. Không sửa vì không được sửa code gốc.

## #4 Quy ước liên hợp phức của phần tử Ω trong H
- MATLAB gốc: `H(3,4) = Ω/2`, `H(4,3) = Ω*/2`.
- Python gốc và lõi mới: `H[3,2] = Ω/2`, `H[2,3] = Ω*/2`.
- Với Ω thực (mọi steady state của repo) hai quy ước trùng nhau. Khi Ω phức (pha tín hiệu RF), dấu của pha bị đảo giữa hai quy ước. Cần chú ý khi so pha tuyệt đối với MATLAB.
