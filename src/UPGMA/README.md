# M2 – p-distance & UPGMA (`src/UPGMA`)

Module thực hiện phần việc **M2**: tính ma trận khoảng cách di truyền ($p$-distance / Hamming) từ tập trình tự đã gióng hàng và dựng cây phát sinh loài **UPGMA** có gốc, xuất định dạng Newick.

## 1. Cấu trúc liên quan trong repo

```text
bioinformatics/
├── data/                    # Dữ liệu đầu vào (ví dụ aln.fasta, metadata.csv)
├── figures/                 # Hình ảnh biểu đồ / cây phát sinh loài
├── results/
│   ├── NJ/                  # Kết quả phần NJ (M3)
│   ├── UPGMA/               # Kết quả phần UPGMA (M2)
│   └── bootstrap/           # Kết quả bootstrap (M4)
├── scripts/
│   ├── manual_example_m4.py # Script ví dụ thủ công cho M4
│   └── run_m4.py            # Script chạy pipeline M4
├── src/
│   ├── __init__.py
│   ├── alignment/           # Module gióng hàng (M1)
│   ├── NJ/                  # Module Neighbor-Joining (M3)
│   ├── bootstrap/           # Module bootstrap (M4)
│   └── UPGMA/               # Module M2 (thư mục hiện tại)
│       ├── __init__.py      # Khai báo Python package
│       ├── m2_upgma.py      # Module Python độc lập tách từ M2_UPGMA.ipynb
│       ├── M2_UPGMA.ipynb   # Notebook chạy đầy đủ pipeline M2
│       └── README.md        # Tài liệu hướng dẫn sử dụng
├── tests/                   # Bộ kiểm thử của repo
└── trees/                   # Tệp cây Newick đầu ra
```

## 2. Yêu cầu môi trường

* **Python:** `>= 3.8` (dùng type hints chuẩn và `from __future__ import annotations`).
* **Chạy module `m2_upgma.py`:** chỉ dùng **thư viện chuẩn Python** (`dataclasses`, `math`, `re`, `typing`), không cần cài thêm package ngoài.
* **Chạy notebook `M2_UPGMA.ipynb`:** cần `numpy`, `pandas`, `matplotlib` (và tùy chọn `scipy` để đối chiếu độ cao các bước gộp với `linkage(..., method="average")`):

```bash
pip install numpy pandas matplotlib scipy jupyter
```

## 3. Quy ước & đặc điểm thuật toán

* **Chuẩn hóa nhãn lá (quy ước M2/M3):** hàm `normalize_label()` thay dấu `.` thành `_` (ví dụ `JX625238.1` → `JX625238_1`) để khớp regex `[A-Za-z0-9_]+`.
* **Kiểm tra dữ liệu đầu vào:** `pairwise_distances()` yêu cầu tối thiểu 2 trình tự, nhãn hợp lệ, cùng độ dài và chỉ chứa các ký tự `A`, `C`, `G`, `T` viết hoa (không có gap). Nếu gọi trực tiếp `pairwise_distances()`, cần tự viết hoa chuỗi trước hoặc đi qua `normalize_alignment()`.
* **Phá hòa xác định (deterministic tie-breaking):** ngưỡng bằng nhau `TOL = 1e-9`. Hàm `closest_pair()` duyệt khóa theo `sorted(dist)` và chỉ đổi ứng viên khi `d < best_dist - TOL`, do đó khi nhiều cặp cùng khoảng cách nhỏ nhất sẽ chọn cặp nhỏ nhất theo thứ tự từ điển ở mọi lần chạy.
* **Định dạng Newick:** `to_newick(..., decimals=8)` làm tròn tối đa 8 chữ số thập phân và bỏ số `0` thừa ở cuối; gốc không gắn độ dài cạnh.

## 4. Mô tả mã nguồn (`m2_upgma.py`)

| Nhóm | Thành phần chính | Chức năng |
|---|---|---|
| Hằng số & chuẩn hóa | `TOL`, `_LABEL_RE`, `normalize_label`, `normalize_alignment` | Ngưỡng hòa `1e-9`, đổi `.` → `_`, chuyển trình tự sang chữ hoa và báo lỗi nếu trùng nhãn sau chuẩn hóa. |
| Cấu trúc & Newick | `UPGMANode`, `preorder`, `leaf_set`, `fmt_length`, `to_newick` | Biểu diễn cây nhị phân có gốc (có `height` và `length`), duyệt cây và xuất chuỗi Newick. |
| Ma trận khoảng cách | `pair`, `check_matrix`, `make_table`, `pairwise_distances` | Kiểm tra hợp lệ ma trận đối xứng và tính khoảng cách Hamming (`kind="count"`) hoặc $p$-distance (`kind="p"`). |
| Thuật toán UPGMA | `closest_pair`, `merged_distance`, `update_table`, `upgma` | Chọn cặp gần nhất có phá hòa cố định, cập nhật khoảng cách trung bình có trọng số và trả `(root, steps)`. |
| Kiểm định cây | `is_ultrametric`, `tree_distances`, `sse` | Kiểm tra tính siêu metric, tính ma trận khoảng cách $W$ trên cây và tổng bình phương sai số $\mathrm{SSE}(D, W)$. |
| Giao diện M2 → M4 | `build_upgma_newick(aln)` | Nhận `dict {nhãn: trình tự}`, tự chuẩn hóa, tính $p$-distance, dựng cây UPGMA và trả chuỗi Newick (phục vụ module bootstrap / `scripts/run_m4.py`). |

## 5. Cách chạy cơ bản

> Lưu ý: `m2_upgma.py` là module thư viện (không có khối `if __name__ == "__main__":`), nên bạn import từ **thư mục gốc của repo** (thư mục chứa `src/`).

### Cách 1: Chạy nhanh bằng lệnh `python3 -c`

```bash
python3 -c "
from src.UPGMA.m2_upgma import build_upgma_newick

aln = {
    'JX625238.1': 'ATGTCTACGTAA',
    'JX625240.1': 'ATGTATAGGTAA',
    'KF849775.1': 'ATGAACACCACA',
}
print(build_upgma_newick(aln))
"
```

Kết quả mong đợi:

```text
((JX625238_1:0.08333333,JX625240_1:0.08333333)N1:0.16666667,KF849775_1:0.25)N2;
```

### Cách 2: Gọi từng bước để lấy ma trận, kiểm tra siêu metric và SSE

```python
from src.UPGMA.m2_upgma import (
    normalize_alignment,
    pairwise_distances,
    upgma,
    to_newick,
    is_ultrametric,
    tree_distances,
    sse,
)

aln = {
    "JX625238.1": "ATGTCTACGTAA",
    "JX625240.1": "ATGTATAGGTAA",
    "KF849775.1": "ATGAACACCACA",
}

norm_aln = normalize_alignment(aln)
labels, D = pairwise_distances(norm_aln, kind="p")
root, steps = upgma(labels, D)
W = tree_distances(root, labels)

print("Labels:", labels)
print("Newick:", to_newick(root, decimals=8))
print("Steps:", len(steps), "| Ultrametric:", is_ultrametric(root), "| SSE:", sse(D, W))
```

Kết quả mong đợi:

```text
Labels: ['JX625238_1', 'JX625240_1', 'KF849775_1']
Newick: ((JX625238_1:0.08333333,JX625240_1:0.08333333)N1:0.16666667,KF849775_1:0.25)N2;
Steps: 2 | Ultrametric: True | SSE: 0.0
```

### Cách 3: Chạy trên dữ liệu thực tế qua `M2_UPGMA.ipynb`

1. Mở notebook từ thư mục gốc repo (hoặc mở trên Google Colab):
   ```bash
   jupyter notebook src/UPGMA/M2_UPGMA.ipynb
   ```
2. Kiểm tra lại đường dẫn đầu vào (`aln.fasta`, `metadata.csv` trong `data/` hoặc thư mục tương ứng trên Colab) và đường dẫn đầu ra (`results/UPGMA/`, `trees/`, `figures/`) ở cell cấu hình đầu tiên.
3. Chọn **Restart & Run All** để tạo ma trận khoảng cách, cây Newick, hình cây và kết quả đánh giá độ phức tạp.
