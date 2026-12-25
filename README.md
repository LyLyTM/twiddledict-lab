# twiddledict-lab

Từ điển twiddle trung tâm của NTT hai lượt (central twiddle dictionaries
for two-pass NTTs), census exact ở quy mô nhỏ: dịch gốc cộng tính
(additive origin shifts), chia hình chữ nhật lũy thừa hai, cyclic so
negacyclic, phủ nghiệm ngắn, và ablation hình học lũy thừa của năm.

**English summary.** Exact small-scale census of central twiddle
dictionaries for two-pass NTTs under an additive origin-shift model:
cyclic exponents `{(a+u)(d+v) mod N}`, negacyclic exponents
`{(2(c+u)+1)(b+v) mod 2N}`, counted up to sign. Headline: centred
intervals are the exact additive optimum in every census run (all
shifts enumerated), yet the centred dictionary still scales like
`N / polylog N` (9390 entries at `N = 65536`, square split), so
additive shifts alone cannot reach the `Theta(sqrt(N log N))` scale
reported in the abstract; geometric multiplier sets `{5^i}` do reach
`N1 + N2 - 1` (511 at `N = 65536`) but are not index lifts, which is
exactly where a kernel condition must do the work. Cyclic dictionaries
cover all short-stage roots for every shift; negacyclic ones never do
in this decomposition. Pure standard library; 21 unit tests; benchmark
of 10 tables in about 45 seconds.

## Nguồn và phạm vi

- Bài báo: Yunjie Li, Jianfei Wang, Chen Yang, *Minimum Central
  Twiddle Dictionaries for Vector and Streaming NTTs*,
  arXiv:2612.40350 (nộp 24/12/2026), https://arxiv.org/abs/2612.40350
- Chỉ đọc abstract. Khẳng định của tác giả (chưa tái lập): dịch gốc
  các phép biến đổi ngắn trong NTT hai lượt làm thay đổi hệ số twiddle
  trung tâm nào trùng nhau; số tối thiểu chính xác hệ số phân biệt cho
  mọi chia hình chữ nhật lũy thừa hai của NTT cyclic/negacyclic, cận
  cho phép phân vùng cổng và hoán vị liên kết tùy ý nếu mỗi kernel lượt
  một có một cột ±1 và mỗi kernel lượt hai có một hàng như vậy; lũy
  thừa có dấu của năm đạt cận kể cả khi phủ định miễn phí; negacyclic
  tối ưu chia giảm cực tiểu từ Theta(sqrt(N) log N) ở hình vuông xuống
  Theta(sqrt(N log N)); cyclic mọi lựa chọn gốc phủ mọi nghiệm ngắn
  thông thường tới dấu; tại 2^24 điểm từ điển cyclic hình vuông giảm
  từ 2.009.954 hệ số phân biệt dưới chỉ số tâm xuống 30.696 (65,5x).
- Lab tự hình thức hoá (không phải định nghĩa gốc của bài báo, công
  thức index central twiddle và điều kiện kernel cần toàn văn):
  cyclic `N = N1*N2`, `n = a + N1*b`, `k = N2*c + d` cho
  `n*k = N2*a*c + a*d + N1*b*d (mod N)`, nên số mũ trung tâm là
  `{(a+u)(d+v) mod N}` sau dịch gốc cộng tính `u, v`; negacyclic
  `n = b + N2*a`, `k = c + N1*d` cho
  `(2k+1)n = (2c+1)b + N2(2c+1)a + 2*N1*d*b (mod 2N)`, số mũ trung
  tâm `{(2(c+u)+1)(b+v) mod 2N}`. Đếm tới dấu (phủ định miễn phí):
  `e ~ e + M/2`. Họ hình học `{5^i}` chỉ là ablation thăm dò gợi ý
  "lũy thừa có dấu của năm" trong abstract, không khẳng định là
  construction của bài báo.

## Phát hiện chính

- **Tâm là tối ưu cộng tính exact**: liệt kê mọi dịch (cyclic
  `u, v in Z_N`; negacyclic `u in Z_N, v in Z_{2N}`) tại
  `(N, N1) = (64,8), (64,4), (256,16), (256,8)` cyclic và
  `(64,8), (64,4)` negacyclic: cực tiểu luôn đạt tại khoảng chỉ số
  tâm quanh 0 (hoặc quanh bội của `N/2`, cùng một từ điển tới dấu);
  số dịch tối ưu là 16–128 tùy ca. Ví dụ `N=256` vuông: base 78,
  tâm 60 (cyclic); base 155, tâm 105 (negacyclic).
- **Nhưng thang vẫn là `N/polylog N`, không phải `sqrt(N)`**: từ điển
  tâm cyclic vuông là 60, 194, 708, 2526, 9390 tại
  `N = 256, 1024, 4096, 16384, 65536`; tỉ số trên `N` giảm chậm
  15/64 -> 4695/32768 (0,234 -> 0,143), đúng dáng bảng nhân
  (multiplication table). Ngoại suy tới `2^24` cho cỡ hai triệu —
  cùng thang con số 2.009.954 "chỉ số tâm" của abstract — trong khi
  cực tiểu 30.696 của bài báo nhỏ hơn khoảng 65 lần. Kết luận của
  lab: dịch gốc trong bài báo không thể chỉ là dịch cộng tính khoảng
  chỉ số; phần việc thật nằm ở cấu trúc khác (điều kiện kernel ±1,
  hoán vị liên kết).
- **Chia tối ưu**: cyclic tâm luôn tối ưu ở chia vuông mọi
  `N <= 65536` kiểm; negacyclic tâm tối ưu ở `N1 = sqrt(N)/2`
  (chia 1:4), tiết kiệm so vuông tăng dần: tỉ số vuông/tối ưu
  105/97 tại `N=256` lên 6551/5869 (~1,116) tại `N=65536` — cùng
  chiều khẳng định abstract rằng tối ưu chia giúp negacyclic, dù
  thang tuyệt đối của lab khác.
- **Phủ nghiệm ngắn**: cyclic mọi dịch đều phủ mọi nghiệm ngắn tới
  dấu (0 ca hỏng trên toàn bộ `N^2` dịch tại bốn ca census, khớp
  khẳng định abstract), nên từ điển mọi giai đoạn bằng đúng từ điển
  trung tâm. Negacyclic trong phân rã của lab không dịch nào phủ đủ
  (0/8192 dịch tại `N=64` cả hai chia): hợp với nghiệm ngắn phình
  105 -> 120 tại `N=256` vuông tâm. Định nghĩa nghiệm ngắn
  negacyclic của bài báo cần toàn văn để đối chiếu.
- **Phủ định miễn phí không luôn tiết kiệm**: tại tâm cyclic vuông
  tích nằm trong `[-N/4, N/4]` nên quotient dấu không gộp thêm gì
  (60 = 60 tại `N=256`); ở base nó tiết kiệm thật. Từ điển tâm đóng
  dưới nghịch đảo (dùng chung hai chiều không tốn thêm: 60 = 60,
  105 = 105) trong khi base phình 78 -> 116 và 155 -> 227.
- **Ablation hình học**: tập nhân tử `{5^i}`, `{5^j}` cho tích
  `{5^{i+j}}` cỡ đúng `N1 + N2 - 1` ở chia vuông (511 tại
  `N=65536`, so 9390 cộng tính tâm) — thang `sqrt(N)` thật. Nhưng
  `{5^i mod N}` rút gọn mod `N1` không phải hoán vị của `Z_{N1}`
  (chu kỳ của 5 mod `2^m` là `2^{m-2}`), nên nó không phải một
  phép nâng chỉ số hợp lệ tự thân: đây chính là chỗ điều kiện kernel
  của bài báo phải gánh. Cận dưới một hàng (row bound) rất yếu:
  16 so cực tiểu 60 tại `N=256` vuông.
- **Góc nhìn streaming**: từ điển từng cột tại tâm `N=256` vuông là
  16 ở mọi cột trừ cột 0 (1 phần tử) — chi phí lưu trữ dồn ở việc
  chia sẻ giữa các cột, không phải trong một cột. Bội số cực đại 31
  (cyclic) và 16 (negacyclic); singleton giảm 10 -> 1 (cyclic) và
  87 -> 16 (negacyclic) khi chuyển base -> tâm.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 10 bảng, ~45 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Việc tiếp theo (v0.2)

Đọc toàn văn đối chiếu định nghĩa dịch gốc/điều kiện kernel ±1 và
cận tối thiểu gốc; chứng minh tâm là tối ưu cộng tính (hiện là census
`N <= 256`); họ nhân tử hình học có điều kiện nâng chỉ số hợp lệ
(hoán vị `Z_{N1}`) và cỡ từ điển của chúng; từ điển mọi giai đoạn
radix-2 dùng chung hai chiều; census dịch negacyclic `N=256` đầy đủ
bằng phá đối xứng.
