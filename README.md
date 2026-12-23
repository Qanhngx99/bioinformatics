# Phát sinh chủng loại và đa dạng di truyền của virus cúm A(H1N1) dựa trên gen HA

Nhóm 07 — MAT3390 Nhập môn Tin sinh học.

Project phân tích 100 trình tự gen HA (1701 nt) của virus cúm A(H1N1) phân lập từ người, thu mẫu 2009–2016, lấy từ NCBI Virus: gióng hàng, tính các chỉ số đa dạng di truyền (S, π, D_xy, F_ST), dựng cây UPGMA và Neighbor-Joining, so sánh hai cây, đánh giá độ tin cậy bằng bootstrap và cây đồng thuận.


## Cấu trúc thư mục

```
bioinformatics/
  README.md  requirements.txt  PhanChiaCongViec.docx
  data/            dữ liệu đầu vào và alignment 
  src/
    alignment/      notebook xử lý dữ liệu, gióng hàng, chỉ số đa dạng (chạy trên Colab) + README
    UPGMA/          m2_upgma.py, M2_UPGMA.ipynb + README
    NJ/             m3_nj.py, neighbor-joining-and-compare.ipynb + README
    bootstrap/      m4_*.py + README (hướng dẫn chạy tích hợp)
  results/
    UPGMA/          dist.csv, upgma.nwk, hình, benchmark gốc của M2
    NJ/             nj.nwk, clade_compare.csv, hình so sánh gốc của M3
    bootstrap/      bảng kết quả tích hợp (.csv)
  trees/           cây Newick tích hợp (UPGMA, NJ, bootstrap, đồng thuận)
  figures/         ảnh kết quả
  scripts/         run_m4.py (toàn trình), manual_example_m4.py
  tests/           test_m4_bootstrap.py
```

## Cài đặt

Cần Python 3.11.

```powershell
python -m venv .venv
.venv\Scripts\activate          # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

## Hướng dẫn sử dụng

Chạy từ thư mục gốc của project, sau khi đã cài đặt như trên.

```powershell
# Chạy 13 test (gồm kiểm tra kết quả tích hợp khớp với kết quả gốc của M2, M3)
python -m pytest -v tests/test_m4_bootstrap.py

# Ví dụ nhỏ A-E (20 nt, B=4) và ví dụ polytomy
python scripts/manual_example_m4.py

# Chạy toàn bộ quy trình từ data/aln.fasta (B=100, seed=42)
python -u scripts/run_m4.py

# Tái tạo nhanh bảng kiểm chứng và hình từ 100 cây bootstrap đã lưu
python -u scripts/run_m4.py --use-cached-boots
```

Các notebook của các phần khác chạy trên Google Colab, xem README trong từng thư mục `src/` ở trên.

## Tái tạo kết quả

Làm theo README của từng phần theo thứ tự dưới đây. Mỗi bước dùng đầu ra của bước trước.

1. **Dữ liệu và alignment**: chạy `data_prep.ipynb` → `alignment.ipynb` trên Colab theo [src/alignment/README.md](src/alignment/README.md). Kết quả là `data/sample.fasta`, `data/metadata.csv`, `data/aln_NW_star.fasta`; sao chép `aln_NW_star.fasta` thành `data/aln.fasta`. Bước này dùng Colab và MEGA (làm thủ công), nên có thể bỏ qua nếu dùng sẵn các file trong `data/`.
2. **UPGMA** và **Neighbor-Joining**: các notebook trong `src/UPGMA/` và `src/NJ/` là bản gốc; cách chạy xem README của từng thư mục. Mã tương ứng đã được đưa vào `m2_upgma.py`, `m3_nj.py` và được `run_m4.py` gọi trực tiếp, nên không bắt buộc chạy lại notebook để có kết quả tích hợp.
3. **Chỉ số đa dạng**: chạy `evaluation.ipynb` để tính S, π, D_xy, F_ST. Chạy sau bước 2 vì notebook dùng `upgma.nwk` của M2 (`results/UPGMA/upgma.nwk`) để sắp thứ tự lá trong ma trận nhiệt; chép file này vào thư mục `BASE` trên Colab cùng với alignment và `metadata.csv`. Xem [src/alignment/README.md](src/alignment/README.md).
4. **Toàn bộ quy trình tích hợp**: chạy `python -u scripts/run_m4.py`. Lệnh này đọc `data/aln.fasta` và `data/metadata.csv`, rồi lần lượt tính ma trận p-distance và cây UPGMA, cây NJ và so sánh clade, bootstrap B = 100 và cây đồng thuận, đối chiếu với Biopython, đo thời gian và vẽ hình. Kết quả nằm trong `results/bootstrap/`, `trees/`, `figures/`. 
5. **Kiểm tra**: chạy `python -m pytest -v tests/test_m4_bootstrap.py`. 
