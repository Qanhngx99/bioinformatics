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
  figures/         hình 300 DPI của M4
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
