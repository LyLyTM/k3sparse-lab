# k3sparse-lab

Tập con thưa và phân hoạch cân bằng trong đồ thị **không tam giác**
(K3-free) — phòng thí nghiệm số nguyên **exact**, thư viện chuẩn
Python thuần.

> English summary: exact-arithmetic laboratory on sparse subsets and
> balanced partitions in triangle-free graphs (Li--Li--Wang--Wang,
> arXiv:2612.40887, abstract only). For 1 <= k <= 6 and
> 7/(6k+6) <= alpha <= 1/k the abstract claims k disjoint alpha*n-sets
> each spanning at most (1/(k+1))(alpha - 1/(k+1)) n^2 edges, tight.
> Full censuses of labelled triangle-free graphs (n=6: 5,789; n=7:
> 133,501) show the literal bound already fails at small n: K_{2,5}
> with k=2, s=3 needs 2 spanned edges against a bound of 14/9, and
> 77 complete-bipartite violations exist for n <= 16 inside the
> stated alpha range (worst ratio 2.04 at n=12, k=6, s=2; the excess
> ratio decays to 1 as n grows, e.g. 1.0062 at n=160, k=2). The tight
> family is exactly K_{n/(k+1), kn/(k+1)}: its optimum equals the
> bound exactly for every k=1..6, every scale tested and every alpha
> in the sweep, and the a-sweep of K_{a,n-a} peaks exactly at
> a = n/(k+1) (with integrality plateaus). The balanced C5 blow-up
> sits at exactly 4/5 of the bound for k=1. Greedy extraction fails
> on 36.2% of n=6 graphs (k=2) and 17.9% of n=7 graphs; dropping
> balance collapses the optimum to 0 on the extremal bipartite
> examples, so balance is load-bearing.

## Nguồn cảm hứng và phạm vi

Bài báo: *Find more sparse subsets and balanced partitions in
K3-free graphs* (Jiaao Li, Xinyuan Li, Yan Wang, Zhouningxin Wang,
arXiv:2612.40887, nộp 24/12/2026). Lab này **chỉ đọc abstract**,
không đọc toàn văn. Abstract khẳng định: với `1 <= k <= 6` và
`7/(6k+6) <= alpha <= 1/k`, mọi đồ thị không tam giác chứa `k` tập
con rời nhau mỗi tập `alpha*n` đỉnh span tối đa
`(1/(k+1))(alpha - 1/(k+1)) n^2` cạnh; trường hợp `alpha = 1/k` là
bài toán phân hoạch cân bằng; với `k >= 2` và `n` đủ lớn chia hết
`k(k+1)`, phân hoạch cân bằng `k` phần mỗi phần span tối đa
`n^2/(k(k+1)^2)` cạnh; mọi kết quả tight. Kèm hệ quả chuẩn `l_p`
khi `p` đủ lớn.

Lab **không** tái lập chứng minh, cấu trúc tight của tác giả hay hệ
quả `l_p` — những phần đó cần toàn văn (đặc biệt quy ước làm tròn
`alpha*n` và ngưỡng "đủ lớn", abstract không ghi cho kết quả đầu).
Lab tính exact: census đầy đủ đồ thị không tam giác có nhãn
`n <= 7`, họ hai phía đầy đủ `K_{a,b}` dạng đóng, blow-up `C5` cân
bằng, Petersen/Mycielski, thuật toán tham lam, mục tiêu `l_p` và
các ablation. Mọi số đều nguyên/`Fraction`, kiểm chứng bằng test +
benchmark 10 bảng (~11 giây).

## Phát hiện chính (exact)

1. **Cận nguyên văn trong abstract sai ở n nhỏ.** Census `n=7`,
   `k=2`, `s=3` (alpha `3/7` nằm trong `[7/18, 1/2]`): đồ thị xấu
   nhất cần **2** cạnh span trong khi cận là `14/9 ≈ 1,556`; đồ thị
   cực trị duy nhất (21 bản có nhãn) là `K_{2,5}`. Census `n=6`,
   `k=3`, `s=2`: xấu nhất 1 so cận `3/4`, cực trị `K_{3,3}` và
   `K_{1,5}`. Quét họ `K_{a,b}` với `n <= 16` trong đúng dải alpha:
   **77 vi phạm**, tỉ số opt/cận lớn nhất `2,04` tại
   `(n,k,s,a) = (12,6,2,1)` (opt 1, cận `24/49`), khe tuyệt đối lớn
   nhất `1,11` tại `(16,2,7,5)`. Với `k=2` cân bằng, tỉ số thừa
   giảm dần về 1 theo `n` (1,080 tại n=10; 1,024 tại n=40; 1,0062
   tại n=160) dù khe tuyệt đối tăng tuyến tính (~`n/18`) — dấu hiệu
   điều kiện "n đủ lớn"/làm tròn bị abstract lược bỏ, không phải
   cận sai tiệm cận.

2. **Họ tight là `K_{n/(k+1), kn/(k+1)}`, chạm cận exact tuyệt
   đối.** Với mọi `k = 1..6` và mọi thang kiểm (n tới 1050), opt
   của phân hoạch cân bằng **bằng đúng** cận `n^2/(k(k+1)^2)`, và
   khi quét alpha (s từ `n/(k+1)` tới `n/k`) opt bằng đúng cận
   `(1/(k+1))(alpha - 1/(k+1)) n^2` tại mọi điểm — kể cả đầu mút
   alpha `= 1/(k+1)` cho opt 0. Quét `a` trong `K_{a,n-a}`: opt đạt
   đỉnh đúng tại `a = n/(k+1)` (n=60, k=2: đỉnh 200 tại
   `a ∈ {19, 20, 40, 41}`, cao nguyên do tính nguyên; `a = 30` cho
   opt 0 vì lấy nguyên hai phía). Với k=3, n=24 đỉnh 12 lặp lại tại
   ba cao nguyên `a ∈ {4,5,6}, {11,12,13}, {18,19,20}` — một tập
   con lấy trọn từ một phía cũng đạt cùng giá trị.

3. **Census n=6 khớp cận tại các điểm chia hết.** `k=2, s=3`: phân
   phối opt `{0: 4106, 1: 1662, 2: 21}`, xấu nhất 2 = cận, cực trị
   `K_{2,4}` (15 bản) và `K_{1,5}` (6 bản) — sao `K_{1,5}` cũng
   cực trị ngang `K_{2,4}`. `k=1, s=4`: xấu nhất 3 = cận, cực trị
   duy nhất `K_{3,3}` (10 bản). `n=7, k=1, s=6`: xấu nhất 8 < cận
   `35/4`, cực trị duy nhất `K_{3,4}` (35 bản); `s=5`: xấu nhất 4 <
   `21/4`, cực trị gồm `K_{2,5}` (630 bản, dãy bậc
   `(2,3,3,3,3,3,3)`) và `K_{3,4}` (35 bản). Hầu hết đồ thị rất
   thưa: 99,2% đồ thị n=7 có hai tập 3 đỉnh rời nhau span 0 cạnh.

4. **Blow-up C5 cân bằng đúng 4/5 cận (k=1).** Mọi `m = 2..20`,
   mọi `s` kiểm từ `3n/5` tới `n-1`: opt/cận `= 0,800` exact, tập
   tối ưu có dạng bỏ trống một phần, lấy đầy hai phần không kề
   nhau rồi lấp dần (`(0, m, 0, m, m)` tại `s = 3n/5`). C5 không
   phải cấu trúc tight cho bài toán này — hai phía đầy đủ thắng.

5. **Petersen và Mycielski M4 ở xa cận.** Petersen: `k=2, s=5` opt
   2 so cận 5,56; `k=1, s=8` opt 9 so 15. M4 (11 đỉnh, 20 cạnh):
   `k=2, s=5` opt 2 so 4,89 và tham lam cho 3 — tham lam sai ngay
   trên đồ thị có tên này; bỏ điều kiện rời nhau opt M4 tụt 2 → 0
   (Petersen giữ nguyên 2).

6. **Tham lam trích tập thưa nhất sai thường xuyên.** Census n=6,
   k=2: sai 36,2% đồ thị (khe 1: 1477, khe 2: 621); k=3: sai 31,7%.
   Census n=7, k=2: sai 17,9% (khe 1: 21643, khe 2: 2278). Trích
   tập thưa nhất trước phá vỡ cấu trúc cân bằng của phần còn lại.

7. **Mục tiêu l_p không đổi đáp án ở census n=6.** Với `k=2, s=3`,
   `p ∈ {1, 2, 4}`: trên cả 5789 đồ thị, cặp tối ưu `l_p` tốt nhất
   theo max luôn đạt đúng opt-max — tối ưu hoá tổng lũy thừa không
   bao giờ phải hy sinh max ở quy mô này (khớp định tính hệ quả
   `l_p` của abstract, dù cơ chế khác).

8. **Ablation: cân bằng và không-tam-giác đều chịu lực.** Bỏ cân
   bằng (phân hoạch tùy ý 2 phần): opt của `K_{2,4}`, `K_{1,5}`,
   `K_{2,5}` sụp 2 → 0 (lấy nguyên hai phía). Cho phép tam giác:
   `K_n` cho opt `C(s,2)`, gần gấp đôi cận (n=12, k=2: 15 so 8).
   Đồ thị hai phía ngẫu nhiên n=60: tìm kiếm cục bộ cho max ≤ 17
   (k=3, p=0,5) và ≤ 55 (p=0,9) so cận 75 — xa cận, đúng kỳ vọng
   cực trị là hai phía đầy đủ lệch hẳn.

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 18 test
python3 -m benchmarks.bench             # 10 bảng, ~11 giây
```

## Cấu trúc

- `k3sparselab/core.py` — cận exact, census đồ thị không tam giác
  có nhãn (đếm cạnh tập con tăng dần trong đệ quy sinh), opt exact
  theo tập con, `K_{a,b}` dạng đóng qua khả thi ngưỡng, blow-up
  C5, Petersen/Mycielski, tham lam, `l_p`, ablation, tìm kiếm cục bộ.
- `tests/test_k3sparselab.py` — 18 test khóa các số liệu trên.
- `benchmarks/bench.py` — 10 bảng tái lập mọi phát hiện.

## Việc tiếp theo (v0.2)

Đọc toàn văn đối chiếu quy ước làm tròn/ngưỡng đủ lớn và cấu trúc
tight gốc; census n=8 bằng phá đối xứng; họ blow-up C5 cho k>=2;
chứng minh dạng đóng opt của `K_{a,b}` và cao nguyên đỉnh; thuật
toán xấp xỉ tốt hơn tham lam (local search trên census); chuẩn
`l_p` với k>=3 và p lớn trên họ tight.
