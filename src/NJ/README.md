# Hướng dẫn chạy module M3: Neighbor-Joining & UPGMA-vs-NJ

## 1. Cấu trúc mã nguồn & kết quả bàn giao

- **Dữ liệu gốc (M1):** `data/aln.fasta`, `data/metadata.csv`, `data/log_loc.csv`, `data/aln_MEGA.fasta`, `data/README.md`.
- **Notebook & đầu ra gốc của M3:** thư mục `M3/` (giữ nguyên bản `neighbor-joining-and-compare.ipynb`).
- **Mã nguồn tích hợp (`src/`):**
  - `src/m3_nj.py`: Neighbor-Joining tự cài (Saitou & Nei 1987) và so sánh UPGMA vs NJ của M3 (khớp 100% bit-for-bit với `M3/nj.nwk` và `M3/clade_compare.csv`).
- **Tệp bàn giao của M3:**
  - `trees/`: `nj.nwk` (cây NJ không gốc).
  - `results/`: `clade_compare.csv` (so sánh clade UPGMA vs split NJ), `dist.csv` (đầu vào từ M2).
- **Phụ thuộc:** `src/m2_upgma.py` (chuẩn hóa alignment, p-distance, UPGMA) và `data/` của M1.

## 2. Thành phần chính của module

| Thành phần | Mô tả |
|---|---|
| `NJNode` | Nút cây NJ (`name`, `children`, `branch_length`); `is_leaf()`, `leaves()`, `to_newick()` |
| `neighbor_joining(dist_matrix, labels)` | Dựng cây NJ không gốc theo Saitou-Nei (1987) |
| `splits_of_unrooted(root)` | Trích tập split từ cây NJ (chuẩn hóa theo phía nhỏ hơn) |
| `compare_upgma_vs_nj(upgma_clades, nj_splits)` | So sánh clade UPGMA vs split NJ → `{common, upgma_only, nj_only}` |
| `build_nj_newick(aln)` | Interface M3 → M4: p-distance (làm tròn 8 chữ số) → Newick |

**Thuật toán NJ:** lặp khi còn > 2 nút, chọn cặp `(i,j)` tối ưu theo `Q = (m-2)·D[i][j] - r[i] - r[j]`, tính `d(i,u) = 0.5·D[i][j] + (r[i]-r[j])/(2(m-2))`, cập nhật `D[u][k] = 0.5·(D[i][k] + D[j][k] - D[i][j])`.

**Ghi chú thiết kế:** Làm tròn 8 chữ số trong `build_nj_newick` để khớp `dist.csv` của M2. Tie-break dùng `q < best_q`. Newick định dạng 6 chữ số thập phân.

## 3. Lệnh chạy tái tạo kết quả M3

```powershell
# 1. Chạy unit & integration test cho M3 (gồm kiểm tra parity 100% với M3/nj.nwk và M3/clade_compare.csv)
python -m pytest -v tests/test_m3_nj.py

# 2. Chạy pipeline M3 độc lập: p-distance (M2) -> NJ -> so sánh UPGMA vs NJ
python -u scripts/run_m3.py

# 3. Tái tạo nhanh kết quả M3 từ dữ liệu đã có (không tính lại p-distance)
python -u scripts/run_m3.py --use-cached-dist
