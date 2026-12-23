# Hướng dẫn chạy chuỗi tích hợp hoàn chỉnh M1 → M2 → M3 → M4

## 1. Cấu trúc mã nguồn & kết quả bàn giao

- **Dữ liệu gốc (M1):** `data/aln.fasta`, `data/metadata.csv`, `data/log_loc.csv`, `data/aln_MEGA.fasta`, `data/README.md`.
- **Notebook & đầu ra gốc của M2, M3:** thư mục `M2/` và `M3/` (giữ nguyên bản).
- **Mã nguồn tích hợp (`src/`):**
  - `src/m2_upgma.py`: Ma trận p-distance & UPGMA tự cài của M2 (khớp 100% bit-for-bit với `M2/upgma.nwk` và `M2/dist.csv`).
  - `src/m3_nj.py`: Neighbor-Joining tự cài & so sánh UPGMA vs NJ của M3 (khớp 100% bit-for-bit với `M3/nj.nwk` và `M3/clade_compare.csv`).
  - `src/m4_bootstrap.py`: Lõi M4 tự cài bằng Python thuần (lấy mẫu lại cột, đếm clade có gốc / split không gốc chống đếm lặp, cây đồng thuận majority-rule `> 50%`, gắn nhãn support).
  - `src/m4_tree_builders.py`: Giao diện thống nhất `build_tree(aln, method)` mặc định gọi M2 (`upgma`) và M3 (`nj`); giữ `build_tree_biopython` làm đối chiếu độc lập.
  - `src/m4_benchmark_verify.py`: Đối chiếu thư viện Biopython 1.88 và đo thời gian/bộ nhớ cho M3, M4.
  - `src/m4_visualize.py`: Vẽ cây dạng tròn tô màu theo năm (300 DPI), biểu đồ phân bố support và biểu đồ benchmark.
- **Tệp bàn giao thống nhất:**
  - `trees/`: `upgma.nwk`, `nj.nwk`, `upgma_supported.nwk`, `nj_supported.nwk`, `consensus.nwk` (= `consensus_nj.nwk`), `consensus_upgma.nwk`, `bootstrap_upgma_100.nwk`, `bootstrap_nj_100.nwk`.
  - `results/`: `dist.csv`, `clade_compare.csv`, `diversity_by_year.csv`, `bootstrap_support.csv`, `bootstrap_summary.csv`, `verification_m4.csv`, `benchmark_m3.csv`, `benchmark_m4.csv`, `group_verification_benchmark.csv`.
  - `figures/`: 6 hình 300 DPI (`tree_nj_bootstrap_circular.png`, `tree_consensus_nj.png`, `tree_upgma_bootstrap_circular.png`, `tree_consensus_upgma.png`, `bootstrap_support_comparison.png`, `m4_benchmark_time_memory.png`).
  - `report/`: `M4_report.md` (báo cáo chi tiết bản tích hợp cuối) và `M4_slides.md` (3 slide + ghi chú vấn đáp).

## 2. Lệnh chạy tái tạo toàn bộ kết quả

```powershell
# 1. Chạy toàn bộ 13 unit & integration test (gồm kiểm tra parity 100% với M2 & M3)
python -m pytest -v tests/test_m4_bootstrap.py

# 2. Chạy ví dụ nhỏ A-E (20 nt, B=4) & ví dụ polytomy
python scripts/manual_example_m4.py

# 3. Chạy toàn trình tích hợp M1 -> M2 -> M3 -> M4 (B=100, seed=42, ~5.5 phút)
python -u scripts/run_m4.py

# 4. Tái tạo nhanh kiểm chứng, bảng tổng hợp & hình vẽ từ 100 cây bootstrap đã lưu (~15 giây)
python -u scripts/run_m4.py --use-cached-boots
```
