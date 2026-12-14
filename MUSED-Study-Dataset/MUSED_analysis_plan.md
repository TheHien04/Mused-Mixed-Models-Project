# Kế hoạch phân tích MUSED cho project GLMM/LMM

## Chốt ý tưởng

**Câu hỏi chính:** Từ Pre đến Post, điểm distress/burden đo lặp trong đời sống hằng ngày thay đổi khác nhau thế nào giữa nhóm trị liệu âm nhạc + TAU và nhóm TAU?

Đây là câu hỏi phù hợp hơn “trị liệu âm nhạc có giảm lo âu không?” vì MUSED tuyển phụ nữ mắc trầm cảm nặng và có đo stress/distress, cortisol, BDI/HDRS; các cột ICD về lo âu chỉ mô tả chẩn đoán đi kèm, không phải thang triệu chứng lo âu đo trước–sau. Vì vậy không nên kết luận về hiệu quả trị lo âu từ dataset này.

**Câu hỏi phụ:** Cortisol có thay đổi Pre–Post khác nhau giữa hai nhóm không, sau khi tính đến thời gian lấy mẫu kể từ lúc thức dậy? Đây là câu hỏi tốt để minh họa GLMM: cortisol dương và lệch phải. Không mặc định rằng cortisol phải giảm; bài báo kèm dataset báo cáo distress tự đánh giá giảm trong IG trong khi cortisol trung bình tăng, nên hai loại kết quả có thể đi khác hướng.

**Phần mở rộng nếu nhóm còn thời gian:** Ghép burden với cortisol theo người–ngày–thời điểm và hỏi distress tức thời có liên hệ với cortisol cùng thời điểm không, sau khi tách khác biệt giữa người khỏi dao động trong một người. Phân tích này cần ghép khóa đúng và nên được ghi rõ là exploratory.

## Vì sao bộ dữ liệu hợp đề

- Dữ liệu thật, công khai và có bài mô tả study.
- 102 người; nhóm điều trị là yếu tố giữa người và Pre/Post là yếu tố lặp lại.
- Momentary burden có 2.448 dòng, cortisol có 1.642 dòng. Cấu trúc đo: **lần đo trong ngày → ngày trong người → người**.
- Có ít nhất hai grouping factors phù hợp để dạy mixed models: người tham gia (`id`) và ngày trong người (`id:time_day`). `time_moment` là thời điểm lấy mẫu; trong mô hình cơ bản nên xem là fixed covariate, không tạo random effect riêng cho từng moment duy nhất.
- Có nhiều explanatory variables. Phân tích chính điều chỉnh `time_moment` và thứ tự ngày trong từng phase; cortisol còn có `relativetime` để tính thời gian từ lúc thức dậy.

## Mô hình dự kiến

### 1. LMM chính: daily distress/burden

```r
burden ~ group * phase + time_moment + day_in_phase +
  (1 + post01 | id) + (1 | id:time_day)
```

- `group`, `phase`, `group × phase`, `time_moment`, `day_in_phase`: fixed effects.
- `(1 + post01 | id)`: mỗi người có mức nền riêng và có thể thay đổi Pre–Post khác mức.
- `(1 | id:time_day)`: cho phép mỗi ngày trong từng người có mức riêng.
- Hệ số `group × phase` là chênh lệch Pre–Post của nhóm trị liệu trừ chênh lệch Pre–Post của đối chứng. Với điểm thấp hơn nghĩa là distress thấp hơn, hệ số âm sẽ nghiêng về mức giảm nhiều hơn ở nhóm trị liệu.

So sánh random-intercept model với random-slope model bằng AIC, kiểm tra hội tụ/singularity và likelihood-ratio test có lưu ý rằng kiểm định phương sai bằng 0 nằm ở biên không gian tham số. Kiểm định interaction bằng LRT giữa mô hình đầy đủ và mô hình bỏ `group × phase`; báo thêm estimate và CI trên thang điểm gốc.

### 2. GLMM phụ: cortisol

```r
cortisol ~ group * phase + spline(relativetime) + day_in_phase +
  (1 + post01 | id) + (1 | id:time_day)
```

Fit Gamma GLMM với log link, đồng thời fit lognormal LMM (`log(cortisol)`) làm ứng viên so sánh. Hệ số interaction của Gamma được trình bày dưới dạng tỷ số/tỷ lệ phần trăm thay đổi tương đối. So sánh phân phối bằng dự đoán ngoài mẫu trên **thang cortisol gốc**; không so sánh AIC của likelihood trên thang log với AIC của Gamma như thể chúng cùng thang đo.

`relativetime` là thời gian từ lúc thức dậy; dùng spline vì đường cortisol trong ngày không nhất thiết tuyến tính. Không đưa các hành vi sau can thiệp vào mô hình chính như thể chúng chắc chắn là confounder: thức ăn/caffeine có missing và có thể nằm trên đường tác động. Có thể thêm caffeine thành sensitivity analysis nếu giải thích rõ estimand.

## Validation dự kiến

- **Người mới:** 5-fold cross-validation, mọi phép đo của cùng một `id` nằm trong cùng fold. Dự đoán fixed part cho người chưa thấy; báo RMSE, MAE và khoảng dự đoán 95% cùng coverage.
- **Người đã có dữ liệu:** giữ lại nguyên một ngày trong từng người, fit trên các ngày còn lại, dùng random effects của người đó để dự đoán ngày giữ lại. Thêm phương sai ngày mới và residual vào khoảng dự đoán; ghi rõ đây là dự đoán ngày mới của người đã biết.
- Với cortisol, dùng cùng các fold theo `id` để so RMSE/MAE Gamma GLMM và lognormal LMM trên thang gốc.
- Validation chỉ chấm outcome quan sát được. Missing outcome không được tự điền; missingness cao hơn ở Post, đặc biệt ở nhóm trị liệu, nên nêu giả định missing-at-random và hạn chế này.

## Liên hệ kiến thức course

| Ý trong slide | Thể hiện trong project |
|---|---|
| Fixed effect | Nhánh điều trị và Pre/Post |
| Interaction | `group × phase`, câu hỏi thay đổi giữa hai nhóm |
| Random intercept | Khác biệt mức nền giữa người; khác biệt ngày trong cùng người |
| Random slope | Mức Pre–Post khác nhau giữa người |
| Nested measurements | Moment trong ngày, ngày trong người, người |
| LMM vs GLMM | Gaussian LMM cho burden; Gamma-log GLMM và lognormal LMM cho cortisol |
| Model comparison | So sánh random structures và dự đoán Gamma/lognormal |
| Prediction/validation | CV tách theo người mới và theo ngày của người đã biết |

## Việc cần kiểm tra trước khi trình bày kết quả cuối

1. Đối chiếu data dictionary để xác nhận ý nghĩa/đơn vị chính thức của `burden`, `relativetime`, `time_moment`, và giá trị burden `101`.
2. Rà missingness và n thực tế trong từng mô hình; không mô tả số hàng nguyên thủy như số phép đo có outcome.
3. Kiểm tra residual plots, convergence, singularity và ảnh hưởng của random slope.
4. Báo cả estimate, CI, p-value, độ lớn hiệu ứng và giới hạn của dữ liệu thiếu; không dùng p-value đơn lẻ để kết luận.
5. Bài báo đã công bố phân tích MUSED. Project nên trình bày đây là **phân tích lại để học và so sánh mô hình/validation**, không nhận là phát hiện mới về hiệu quả điều trị.

Cortisol export hiện có `time_moment` mã 2–6, trong khi bài báo mô tả sáu thời điểm lấy mẫu. Phân tích chỉ dùng các cortisol đã ghi nhận và `relativetime`; không tự tạo code 1 hay giá trị còn thiếu.

## Chia việc cho nhóm hai người

- **Bạn 1:** mô tả dataset/missingness, câu hỏi chính và LMM burden; kiểm tra residuals.
- **Bạn 2:** cortisol Gamma GLMM so với lognormal LMM; validation và diễn giải tỷ lệ hiệu ứng.
- **Cả hai:** thống nhất định nghĩa outcome, xem lại assumptions, và luyện giải thích `group × phase` bằng ngôn ngữ đời thường.

## Tài liệu study

Gaebel, C., Jarczok, M. N., Aguilar-Raab, C., Rittner, S., Warth, M., Stoffel, M., & Ditzen, B. (2025). *Psychobiological Stress Regulation in Depressive Women Achieved Through Group Music Therapy: Results From the Randomised-Controlled Music Therapy for Depression Study*. **Stress and Health, 41**, e70026. https://doi.org/10.1002/smi.70026. Bản PDF trong thư mục dataset mô tả thiết kế, phép đo EMA/cortisol, và mô hình 3 tầng (trang 1–5).
