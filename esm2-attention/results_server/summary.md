# ESM-2 attention vs. the k-mer baselines

Scored on the whole test split: **16,944 fragments** (416 plasmid + 16528 chromosome). Every metric is weighted back to the full split (16,944 fragments, 416 plasmid = 2.455%).

All models below are scored on exactly these fragments with the same threshold protocol: the decision threshold is chosen on the weighted validation set and then applied to the test set.

ESM-2 rows are the **full** regime unless stated otherwise; regimes run: full, balanced.

## 1. Head-to-head at the default threshold 0.5

| model | accuracy | balanced_accuracy | precision | recall | specificity | f1 | mcc | auroc | auprc |
|---|---|---|---|---|---|---|---|---|---|
| always-chromosome | 0.9754 | 0.5000 | 0.0000 | 0.0000 | 1.0000 | 0.0000 | 0.0000 | 0.5000 | 0.0246 |
| **esm2 (ensemble, best epoch)** | 0.8240 | 0.8231 | 0.1052 | 0.8221 | 0.8241 | 0.1866 | 0.2540 | 0.9035 | 0.2251 |
| esm2 (ensemble, final epoch) | 0.8613 | 0.8129 | 0.1234 | 0.7620 | 0.8638 | 0.2125 | 0.2701 | 0.8953 | 0.2303 |
| **esm2+gc (ensemble, best epoch)** | 0.8359 | 0.8385 | 0.1142 | 0.8413 | 0.8357 | 0.2011 | 0.2722 | 0.9111 | 0.2916 |
| esm2+gc (ensemble, final epoch) | 0.8389 | 0.8296 | 0.1139 | 0.8197 | 0.8394 | 0.1999 | 0.2674 | 0.9042 | 0.2821 |
| **esm2+ori (ensemble, best epoch)** | 0.8205 | 0.8330 | 0.1057 | 0.8462 | 0.8199 | 0.1880 | 0.2594 | 0.9000 | 0.2431 |
| esm2+ori (ensemble, final epoch) | 0.8407 | 0.8094 | 0.1103 | 0.7764 | 0.8423 | 0.1931 | 0.2532 | 0.8868 | 0.2204 |
| **esm2+gc+ori (ensemble, best epoch)** | 0.8415 | 0.8332 | 0.1161 | 0.8245 | 0.8420 | 0.2035 | 0.2718 | 0.9081 | 0.2881 |
| esm2+gc+ori (ensemble, final epoch) | 0.8565 | 0.8257 | 0.1233 | 0.7933 | 0.8581 | 0.2135 | 0.2764 | 0.9065 | 0.2780 |

## 2. Head-to-head at the validation-tuned threshold

| model | accuracy | balanced_accuracy | precision | recall | specificity | f1 | mcc | auroc | auprc |
|---|---|---|---|---|---|---|---|---|---|
| **esm2 (best epoch) @ 0.879** | 0.9599 | 0.6772 | 0.2729 | 0.3798 | 0.9745 | 0.3176 | 0.3018 | 0.9035 | 0.2251 |
| **esm2+gc (best epoch) @ 0.875** | 0.9654 | 0.6589 | 0.3111 | 0.3365 | 0.9812 | 0.3233 | 0.3059 | 0.9111 | 0.2916 |
| **esm2+ori (best epoch) @ 0.874** | 0.9608 | 0.6764 | 0.2794 | 0.3774 | 0.9755 | 0.3211 | 0.3050 | 0.9000 | 0.2431 |
| **esm2+gc+ori (best epoch) @ 0.848** | 0.9573 | 0.6922 | 0.2638 | 0.4135 | 0.9710 | 0.3221 | 0.3093 | 0.9081 | 0.2881 |

## 3. ESM-2 run-to-run spread (individual seeds, weighted, threshold 0.5)

| model | accuracy | balanced_accuracy | precision | recall | specificity | f1 | mcc | auroc | auprc |
|---|---|---|---|---|---|---|---|---|---|
| esm2 seed 42 (best epoch 50 of 58) | 0.8614 | 0.7989 | 0.1199 | 0.7332 | 0.8646 | 0.2062 | 0.2590 | 0.8680 | 0.2103 |
| esm2 seed 142 (best epoch 19 of 27) | 0.7190 | 0.7903 | 0.0711 | 0.8654 | 0.7153 | 0.1313 | 0.1963 | 0.8699 | 0.1672 |
| esm2 seed 242 (best epoch 32 of 40) | 0.8420 | 0.7925 | 0.1071 | 0.7404 | 0.8446 | 0.1871 | 0.2411 | 0.8746 | 0.1958 |
| esm2 seed 342 (best epoch 26 of 34) | 0.8706 | 0.7849 | 0.1227 | 0.6947 | 0.8750 | 0.2086 | 0.2549 | 0.8752 | 0.1853 |
| esm2 seed 442 (best epoch 40 of 48) | 0.8439 | 0.8204 | 0.1145 | 0.7957 | 0.8451 | 0.2002 | 0.2636 | 0.8893 | 0.2182 |
| **esm2 ensemble (mean probability)** | 0.8240 | 0.8231 | 0.1052 | 0.8221 | 0.8241 | 0.1866 | 0.2540 | 0.9035 | 0.2251 |
| esm2+gc seed 42 (best epoch 30 of 38) | 0.8322 | 0.7921 | 0.1023 | 0.7500 | 0.8343 | 0.1800 | 0.2353 | 0.8688 | 0.2295 |
| esm2+gc seed 142 (best epoch 19 of 27) | 0.7323 | 0.8101 | 0.0763 | 0.8918 | 0.7283 | 0.1406 | 0.2122 | 0.8855 | 0.2432 |
| esm2+gc seed 242 (best epoch 32 of 40) | 0.8319 | 0.8013 | 0.1041 | 0.7692 | 0.8334 | 0.1834 | 0.2420 | 0.8851 | 0.2596 |
| esm2+gc seed 342 (best epoch 11 of 19) | 0.7730 | 0.8192 | 0.0869 | 0.8678 | 0.7706 | 0.1580 | 0.2297 | 0.8960 | 0.2300 |
| esm2+gc seed 442 (best epoch 33 of 41) | 0.8533 | 0.8077 | 0.1170 | 0.7596 | 0.8557 | 0.2028 | 0.2601 | 0.8907 | 0.2705 |
| **esm2+gc ensemble (mean probability)** | 0.8359 | 0.8385 | 0.1142 | 0.8413 | 0.8357 | 0.2011 | 0.2722 | 0.9111 | 0.2916 |
| esm2+ori seed 42 (best epoch 24 of 32) | 0.8322 | 0.8144 | 0.1072 | 0.7957 | 0.8331 | 0.1889 | 0.2520 | 0.8810 | 0.2213 |
| esm2+ori seed 142 (best epoch 18 of 26) | 0.8358 | 0.8057 | 0.1070 | 0.7740 | 0.8374 | 0.1880 | 0.2476 | 0.8762 | 0.1879 |
| esm2+ori seed 242 (best epoch 19 of 27) | 0.8165 | 0.8075 | 0.0989 | 0.7981 | 0.8169 | 0.1759 | 0.2387 | 0.8789 | 0.2006 |
| esm2+ori seed 342 (best epoch 24 of 32) | 0.8521 | 0.7894 | 0.1118 | 0.7236 | 0.8553 | 0.1937 | 0.2451 | 0.8731 | 0.2037 |
| esm2+ori seed 442 (best epoch 19 of 27) | 0.7986 | 0.8112 | 0.0932 | 0.8245 | 0.7980 | 0.1674 | 0.2336 | 0.8770 | 0.1862 |
| **esm2+ori ensemble (mean probability)** | 0.8205 | 0.8330 | 0.1057 | 0.8462 | 0.8199 | 0.1880 | 0.2594 | 0.9000 | 0.2431 |
| esm2+gc+ori seed 42 (best epoch 32 of 40) | 0.8636 | 0.8035 | 0.1227 | 0.7404 | 0.8667 | 0.2105 | 0.2644 | 0.8846 | 0.2424 |
| esm2+gc+ori seed 142 (best epoch 20 of 28) | 0.8263 | 0.8231 | 0.1062 | 0.8197 | 0.8264 | 0.1881 | 0.2552 | 0.8912 | 0.2505 |
| esm2+gc+ori seed 242 (best epoch 18 of 26) | 0.7773 | 0.8296 | 0.0899 | 0.8846 | 0.7746 | 0.1632 | 0.2383 | 0.8901 | 0.2337 |
| esm2+gc+ori seed 342 (best epoch 24 of 32) | 0.8429 | 0.8058 | 0.1106 | 0.7668 | 0.8448 | 0.1933 | 0.2519 | 0.8855 | 0.2406 |
| esm2+gc+ori seed 442 (best epoch 16 of 24) | 0.8588 | 0.8140 | 0.1220 | 0.7668 | 0.8611 | 0.2106 | 0.2690 | 0.8924 | 0.2525 |
| **esm2+gc+ori ensemble (mean probability)** | 0.8415 | 0.8332 | 0.1161 | 0.8245 | 0.8420 | 0.2035 | 0.2718 | 0.9081 | 0.2881 |

## 4. Replicon-level (mean probability over a replicon's fragments)

| model | accuracy | balanced_accuracy | precision | recall | specificity | f1 | mcc | auroc | auprc |
|---|---|---|---|---|---|---|---|---|---|
| **esm2 (best epoch)** | 0.9302 | 0.9244 | 0.9412 | 0.8889 | 0.9600 | 0.9143 | 0.8565 | 0.9753 | 0.9724 |
| **esm2+gc (best epoch)** | 0.9225 | 0.9178 | 0.9231 | 0.8889 | 0.9467 | 0.9057 | 0.8403 | 0.9716 | 0.9727 |
| **esm2+ori (best epoch)** | 0.9302 | 0.9270 | 0.9245 | 0.9074 | 0.9467 | 0.9159 | 0.8564 | 0.9736 | 0.9766 |
| **esm2+gc+ori (best epoch)** | 0.9457 | 0.9404 | 0.9608 | 0.9074 | 0.9733 | 0.9333 | 0.8887 | 0.9741 | 0.9775 |

## 5. Class-balance regimes

`full` trains on the split's natural plasmid rate with `pos_weight = n_neg/n_pos`, so the training distribution matches the evaluation distribution. `balanced` resamples to 1:1, which is the condition the laptop's stratified subsample imposed implicitly.

| model | accuracy | balanced_accuracy | precision | recall | specificity | f1 | mcc | auroc | auprc |
|---|---|---|---|---|---|---|---|---|---|
| esm2 [full] | 0.8240 | 0.8231 | 0.1052 | 0.8221 | 0.8241 | 0.1866 | 0.2540 | 0.9035 | 0.2251 |
| esm2 [balanced] | 0.7545 | 0.8249 | 0.0833 | 0.8990 | 0.7508 | 0.1524 | 0.2279 | 0.9047 | 0.1915 |
| esm2+gc [full] | 0.8359 | 0.8385 | 0.1142 | 0.8413 | 0.8357 | 0.2011 | 0.2722 | 0.9111 | 0.2916 |
| esm2+gc [balanced] | 0.7923 | 0.8303 | 0.0946 | 0.8702 | 0.7904 | 0.1706 | 0.2445 | 0.9055 | 0.2264 |
| esm2+ori [full] | 0.8205 | 0.8330 | 0.1057 | 0.8462 | 0.8199 | 0.1880 | 0.2594 | 0.9000 | 0.2431 |
| esm2+ori [balanced] | 0.7629 | 0.8246 | 0.0852 | 0.8894 | 0.7597 | 0.1555 | 0.2301 | 0.9042 | 0.2141 |
| esm2+gc+ori [full] | 0.8415 | 0.8332 | 0.1161 | 0.8245 | 0.8420 | 0.2035 | 0.2718 | 0.9081 | 0.2881 |
| esm2+gc+ori [balanced] | 0.7888 | 0.8273 | 0.0929 | 0.8678 | 0.7868 | 0.1679 | 0.2410 | 0.9047 | 0.2332 |

## 6. Fragments with no callable ORF

The ORF pathway is blind to these by construction; only the auxiliary whole-fragment features can separate them.

_no ORF-free fragments with both classes present_

## 7. Set sizes and ORF statistics

| split | fragments | plasmid | effective size | ORFs per fragment |
|---|---|---|---|---|
| train | 79,094 | 2,205 | 79,094 | 77.77 |
| validation | 16,891 | 454 | 16,891 | 76.52 |
| test | 16,944 | 416 | 16,944 | 79.25 |

## 8. Cost

| item | value |
|---|---|
| ESM-2 embedding | see the embedding job log |
| device | cuda |
| hidden size | 320 |
| attention-head training, median seconds per seed | 437 s |
| median seconds per training epoch | 13 s |
| seeds per variant | 5 |
| variants x regimes | 4 x 2 |
