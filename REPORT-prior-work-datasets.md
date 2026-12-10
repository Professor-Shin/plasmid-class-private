# งานเก่าสร้างชุดข้อมูลกันยังไง — อ่านจากโค้ดและ Methods จริง

> สำรวจ 2026-12-10 · อ่านจาก **สคริปต์ใน repo และ Methods ของเปเปอร์** ไม่ใช่จากบทคัดย่อ
> จุดประสงค์: ตอบว่าเกณฑ์ที่เราตั้งเองข้อไหนเป็นมาตรฐานวงการ ข้อไหนเราเข้มกว่า ข้อไหนเราหย่อนกว่า
>
> เอกสารนี้เป็น **บันทึกหลักฐาน** ไม่ใช่เอกสารตัดสินใจ — การตัดสินใจอยู่ใน
> [PLAN-dataset-v2.md](PLAN-dataset-v2.md) ซึ่งห้ามแก้

---

## ตารางเปรียบเทียบ

| | positives มาจาก | negatives มาจาก | แหล่งเดียวกัน? | dereplication | fragment | คุมสัดส่วนคลาส | แบ่ง split |
|---|---|---|---|---|---|---|---|
| **PlasFlow** 2018 | พลาสมิดใน RefSeq complete genome | โครโมโซมใน assembly เดียวกัน | ✅ | ❌ แค่ 1 genome/species | 10 kb คงที่ · n ∝ ความยาว × coverage | coverage ต่าง: พลาสมิด 0.75 โครโมโซม 0.05 = **oversample 15×** | ❌ **สุ่มระดับ fragment** |
| **PlasClass** 2020 | PLSDB | RefSeq chromosomes (13,491) | ❌ | ไม่มีในโค้ด | bins 1/10/100/500 kb · n = ⌈Σlen×5/L⌉ cap 90k | **จำนวนเท่ากันเป๊ะ** by construction | สุ่ม ¼ ระดับ sequence |
| **PLASMe** 2023 | PLSDB (33,125) | NCBI complete+representative (4,005) | ❌ | ❌ | sliding window 200–4000 bp | **class weight** max(N)/N_i | ✅ **temporal แยกวันที่ราย order** |
| **PlasmidHunter** 2024 | gff ของ RefSeq complete genome 37,098 ตัว → 41,608 พลาสมิด | gff ชุดเดียวกัน → 37,372 โครโมโซม | ✅ | ❌ | **1 fragment/sequence** · สุ่มยาว **1–100 kbp** | **30,000 + 30,000 สุ่มเท่ากัน** | ❌ สุ่ม 75/25 ระดับ sequence + 10-fold CV |
| **Deeplasmid** 2022 | ACLAME (1,017) + PLSDB (26,470) | RefSeq bacteria 40,000 จาก 930 genus + archaea 3,094 | ❌ | เฉพาะกับ test set ภายนอก (90% id/90% cov) | 300 bp · m = 10 + √(len/20) **sublinear** | "balanced set" 6×10⁵ | 6-fold CV + test set อิสระจาก IMG |
| **geNomad** 2024 | PLSDB 2020_11_19 + RefSeq archaeal plasmid + พลาสมิดจาก metagenome | GTDB r202 **1 genome ต่อ family** (2,886 bac + 336 arc) | ❌ | ✅ **ANI ≥97% ครอบคลุม ≥95%** (เฉพาะพลาสมิด/ไวรัส) | ความยาวสุ่มจาก **การแจกแจงจริงของ IMG/M metagenome** ขั้นต่ำ 3,000 bp | ถ่วงน้ำหนักให้ทุก RC มีน้ำหนักรวมเท่ากัน | ✅ **สุ่มระดับ RC** · โครโมโซม 1 genome = 1 RC |
| **Platon** 2020 | RefSeq plasmid DB + PlasmidFinder | complete RefSeq chromosomes | ❌ | ไม่พบ | Monte Carlo artificial fragments | ไม่เกี่ยว (RDS เป็นสถิติ ไม่ใช่ ML) | ❌ **ไม่มี split** |
| **MOB-suite** 2018/20 | NCBI closed plasmids | ไม่มีชุดโครโมโซม | — | ✅ Mash complete-linkage | — | — | — |
| **เรา (v2)** | พลาสมิดใน RefSeq complete genome | โครโมโซมใน assembly เดียวกัน | ✅ | ✅ **ANI ≥95%** (ทั้งสองคลาส) | สุ่มยาว 1–100 kb · **cap 8/replicon** | ไม่บังคับ — ได้ 30.6% ตามธรรมชาติของ cap | ✅ **ระดับ cluster + assembly ไม่ข้าม split** |

---

## รายละเอียดที่ยืนยันแล้ว

### PlasFlow (Krawczyk et al., NAR 2018)

สคริปต์อยู่ใน `smaegol/PlasFlow/scripts` pipeline คือ `PlasFlow_preprocessing.sh`

- ดึงจาก `assembly_summary.txt` ของ bacteria + archaea แล้ว `grep "Complete Genome"`
  (grep ทั้งบรรทัด ไม่ได้เจาะคอลัมน์ assembly_level) จากนั้น `awk -F "\t" '$21=="" {print $0}'`
  ตัด genome ที่ถูก exclude จาก RefSeq
- เลือก 1 genome ต่อ species taxid — **แต่เขียนว่า `cut -f7 | uniq | sort -n`** คือ `uniq`
  มาก่อน `sort` จึงตัดได้แค่ตัวซ้ำที่ติดกัน ของซ้ำที่ไม่ติดกันรอด
- ป้ายคลาสมาจาก `RefSeq-release82.catalog.filtered` คอลัมน์ `plasmid`
  โค้ดเช็ก `if (isplasmid == "chromosome")` อะไรที่ไม่ใช่คำนี้ถือเป็นพลาสมิดหมด
  คอมเมนต์ในไฟล์บอกเองว่า "should be manually edited to correct wrong annotations"
- fragment: `SAMPLE_LENGTH <- 10000` · `FRACTION_COVERED_PLASMIDS <- 0.75` ·
  `FRACTION_COVERED_CHROMOSOMES <- 0.05` · `no_samples <- ceiling(x_length/sample_length * fraction_covered)`
- **split: `train_test_split(features, ..., stratify=...)` บนแถวที่เป็น fragment**
  และไฟล์ที่ป้อนเข้าไปตัดคอลัมน์ annotation 14 คอลัมน์แรกทิ้ง (ซึ่งมี accession อยู่)
  → **fragment ของ replicon เดียวกันไปอยู่ได้ทั้ง train และ test**
- `testing_tfidf = transformer.fit_transform(testing_features)` — fit TF-IDF ใหม่บน test
  และ ValidationMonitor ประเมินบน test ทุก 50 step → ไม่มี held-out จริง

### PlasClass (Pellow et al., PLoS Comput Biol 2020)

โค้ดจริงอยู่ที่ `plasclass/train.py` (ไม่ใช่ `train.py` ที่ root)

- รับ FASTA สองไฟล์จากผู้ใช้ `-p` พลาสมิด `-c` โครโมโซม **repo ไม่มีสคริปต์ดาวน์โหลดเลย**
- `coverage=5` · `num_frags = min(90000, ceil(tot_seq_len*coverage/length))`
- **`num_frags` คำนวณจากความยาวพลาสมิดอย่างเดียว แล้วส่งตัวเลขเดียวกันไปสุ่มโครโมโซม**
  → สองคลาสมี fragment เท่ากันเป๊ะโดยโครงสร้าง ไม่ใช่โดยขั้นตอน balance
- `LogisticRegression(solver='liblinear')` ไม่ตั้ง `class_weight`
- เลือก sequence ต้นทางด้วย `np.random.choice(..., p=length_fractions)` = ∝ ความยาว
  และต่อปลายแบบวงกลมถ้า fragment สั้นเกิน

### PLASMe (Tang et al., NAR 2023)

- พลาสมิดจาก PLSDB 33,125 ตัว (ตัดที่สั้นกว่า 1k และยาวกว่า 350k ออก)
- โครโมโซมจาก NCBI complete + representative → 4,005 ตัว หลังตัด header ที่มีคำว่า
  plasmid / mitochondrial / chloroplast
- train: 26,451 พลาสมิด vs 3,530 โครโมโซม → ถ่วงด้วย `max(N_plasmid, N_chrom)/N_i`
- test: 6,674 พลาสมิด vs 475 โครโมโซม → **สุ่มตัดโครโมโซมให้ได้ 6,674 fragment** เพื่อให้สมดุล
- **temporal split แบบตั้งวันที่แยกราย order** ให้ได้สัดส่วน train:test ≈ 4:1 (ตารางวันที่อยู่ใน Table S4)
- ไม่พบขั้นตอน dedup ของชุด train/test (มีแค่ "ตัด training sequence ที่เหมือน test" สำหรับ CAMI2)

### PlasmidHunter (Tian et al., Brief Bioinform 2024)

- **แหล่งเดียวกันทั้งสองคลาส**: gff ของ complete prokaryotic genome 37,098 ตัว (6 พ.ย. 2023)
  → 37,372 โครโมโซม + 41,608 พลาสมิด
- **กฎขนาด (ใช้กรองป้ายที่น่าสงสัย ไม่ใช่กฎทำนาย)**: เป็นโครโมโซมถ้า annotation เขียน
  'chromosome' **และ > 900 kbp** · เป็นพลาสมิดถ้าเขียน 'plasmid' **และ < 600 kbp**
  → ตัดทิ้ง 918 โครโมโซม + 802 พลาสมิด
  *(นี่คือกฎที่เราวัดแล้วปฏิเสธ เพราะมันลบโครโมโซมของ endosymbiont จริง)*
- fragment: สุ่มจุดเริ่มและ**สุ่มความยาว 1–100 kbp** หนึ่ง fragment ต่อ sequence
- **สุ่ม 30,000 + 30,000** แล้วกัน 3,000 + 3,000 ไว้เป็น test
- split: `train_test_split` 75/25 ระดับ sequence + 10-fold CV
  ไม่มีการจัดกลุ่มตาม genome, taxonomy หรือเวลา

### Deeplasmid (Andreopoulos et al., NAR 2022)

- พลาสมิดจาก ACLAME (1,056 − 39) + PLSDB (27,939 − 1,469) ยาว 1–330 kb
- โครโมโซม "40,000 sequences from 930 different genera from the RefSeq.bacteria dataset"
  ตัดพลาสมิด/mitochondria/chloroplast **ด้วยชื่อใน FASTA header** + archaea 3,094 จาก 45 genus
- "supervised learning on the balanced set of 6 × 10⁵ data points"
- `m = 10 + sqrt(seq_len/20)` subsample 300 bp ต่อ scaffold — **เป็น sublinear**
  โครโมโซม 5 Mb ได้ ~510 ชิ้น พลาสมิด 50 kb ได้ ~60 ชิ้น = 8.5:1 ไม่ใช่ 100:1
- test set อิสระจาก IMG 3,280 scaffold หลังตัดตัวที่เหมือน training ที่ 90% identity / 90% coverage

### geNomad (Camargo et al., Nat Biotechnol 2024) — อ้างคำต่อคำ

> "Prokaryotic genomes (2,886 bacterial and 336 archaeal) were retrieved from GTDB (release 202).
> To mitigate taxonomic bias, we only used the genome with the highest quality score
> (completeness − 5 × contamination − 0.05 × no. scaffolds) **per GTDB family**."

> "Plasmids were removed by identifying sequences containing the word 'plasmid' in their header
> or sharing at least half of their genes with any plasmid in the PLSDB database."

**กฎ core gene ที่เรารับมา — ข้อความต้นฉบับ:**

> "To identify **chromosome sequences that were mislabeled as plasmids**, we performed gene
> prediction with Prodigal (version 2.6.3, parameters: '-m -p meta') and used hmmsearch
> (HMMER version 3.3.2, parameter: '--cut_ga') to match the proteins to sets of single-copy
> genes (**ar122 and bac120**, from GTDB). **Scaffolds encoding two or more single-copy genes
> were discarded.**"

> "scaffolds with **ANI ≥ 97% over at least 95% of the length of the shorter sequence** were
> clustered using a greedy algorithm, and the longest sequence within each cluster was selected
> as the representative. Scaffolds shorter than 2,000 bp were discarded."

ผลสุดท้าย: โครโมโซม prokaryote 300,990 · โครโมโซม eukaryote 42,595 · พลาสมิด 41,424 · ไวรัส 240,411

**Reference cluster (RC) — กลไกที่ตรงกับ `keep_assembly_together` ของเรา:**

> "RCs would serve two purposes: (1) to minimize representation bias in model training, by
> **downweighting the sequences within large RCs so that the total weight within each RC was
> the same**; and (2) to allow informed cross-validation splits, where the sequences of a given
> RC will remain together in either the train or test sets"

> "...tuning the resolution parameter to make the average within-cluster AAI close to 95%.
> In total, we obtained 32,134 plasmid RCs and 215,618 virus RCs. **Because prokaryotic and
> eukaryotic scaffolds are organized in genomes, we treated all the sequences within a given
> genome as members of the same RC.** The RCs were randomly assigned to five distinct data splits"

**fragment:**

> "We first built an empirical length distribution from all public IMG/M metagenomes
> (as of 11 September 2021) and truncated the distribution to a minimum of 3,000 bp. Next, we
> split the sequences of our final selection into fragments whose lengths were randomly drawn
> from the distribution."

**score calibration** — ตัวเดียวในวงการที่จัดการ prior ตอน deploy:

> "1,000,000 artificial communities with varying proportions of chromosome, plasmid and virus
> sequences were generated by random sampling of the train dataset. For each community, scores
> were calibrated using an isotonic regression..."

### Platon / MOB-suite

- **Platon**: RDS คำนวณบน complete RefSeq replicon ทั้งชุด **ไม่มี train/test split**
  threshold มาจาก Monte Carlo simulation ของ fragment เทียม
  (sensitivity RDS = −7.9 · specificity RDS = 0.7 · accuracy = 0.1)
- **MOB-suite**: ฐานข้อมูลพลาสมิดจาก NCBI จัดกลุ่มด้วย Mash complete-linkage
  **ไม่มีชุดโครโมโซมในฐานข้อมูล** — การกรองโครโมโซมเป็น filter ฝั่งผู้ใช้ที่จะใช้หรือไม่ใช้ก็ได้

---

## 6 รูปแบบที่เห็นเมื่อเอามาวางเรียงกัน

### 1. source confound เป็นเรื่องปกติ ไม่ใช่ข้อยกเว้น

**5 จาก 7** ตัวดึงพลาสมิดจากฐานข้อมูลพลาสมิดที่ curate มาแล้ว (PLSDB/ACLAME) แต่ดึงโครโมโซม
จากฐานข้อมูลจีโนม มีแค่ **PlasFlow, PlasmidHunter และเรา** ที่ใช้แหล่งเดียวกันทั้งสองคลาส

ทำไมสำคัญ: PLSDB ไม่ได้สุ่มมาจากธรรมชาติ มันเอนไปทางพลาสมิดที่คนสนใจทางคลินิก
(ดื้อยา, Enterobacteriaceae) และผ่านการ curate คนละแบบกับ RefSeq
โมเดลจึงเรียน "หน้าตาแบบที่คนเก็บพลาสมิดจะเก็บ" ได้ แทนที่จะเรียน "ความเป็นพลาสมิด"

### 2. แทบไม่มีใคร dereplicate ก่อนแบ่ง split

มีแค่ **geNomad** (ANI ≥97%) กับ **MOB-suite** (Mash) ที่จัดกลุ่มตามความคล้าย
PlasFlow/PlasClass/PLASMe/PlasmidHunter ไม่มีเลย Deeplasmid มีเฉพาะตอนเทียบกับ test set ภายนอก

ของเราอยู่ที่ **ANI ≥95%** ซึ่ง**เข้มกว่า geNomad** เพราะ threshold ต่ำกว่าแปลว่ายุบรวมกันมากกว่า

### 3. ทุกตัวบังคับสัดส่วนคลาส — ไม่มีใครเทรนที่ prevalence ธรรมชาติ

| | วิธี | ผล |
|---|---|---|
| PlasClass | คัดลอกจำนวน fragment ข้ามคลาส | 1:1 |
| PlasmidHunter | สุ่ม 30,000 + 30,000 | 1:1 |
| PLASMe | class weight `max(N)/N_i` | 1:1 เชิงผล |
| Deeplasmid | "balanced set" | 1:1 |
| PlasFlow | coverage 0.75 vs 0.05 | oversample พลาสมิด 15× |
| geNomad | ถ่วงให้ทุก RC น้ำหนักรวมเท่ากัน | 32,134 plasmid RC vs ~3,222 chromosome RC |

**นี่คือปัญหาที่ไม่มีใครพูดถึง**: ทุกตัวเทรนที่ ~50% แล้วเอาไปใช้กับข้อมูลจริงที่พลาสมิดเป็น
1–5% ของ contig → precision พังตอน deploy

**geNomad เป็นตัวเดียวที่แก้** ด้วย score calibration model ที่สร้างชุมชนเทียม 1,000,000 ชุด
ที่มีสัดส่วนต่างกัน แล้วเรียน isotonic regression ให้ปรับคะแนนตามองค์ประกอบจริงของตัวอย่าง

### 4. leakage ตอนแบ่ง split พบได้ทั่วไป

เรียงจากดีไปแย่:

1. **geNomad** — สุ่มระดับ RC และโครโมโซมของ genome เดียวกันอยู่ RC เดียวกัน = ตรงกับของเรา
2. **PLASMe** — temporal แยกราย order (แต่ไม่ dedup)
3. **Deeplasmid** — 6-fold CV + test set อิสระที่กรอง 90/90
4. **PlasClass** — สุ่ม ¼ ระดับ sequence ไม่คุมตัวที่เกือบเหมือนกัน
5. **PlasmidHunter** — สุ่มระดับ sequence โครโมโซมกับพลาสมิดของจีโนมเดียวกันแยกข้าง split ได้
6. **PlasFlow** — **สุ่มระดับ fragment** fragment ของ replicon เดียวกันอยู่ทั้งสองฝั่ง

gate ข้อ 1–3 ของเรา (assembly / replicon / cluster ไม่ข้าม split) **ไม่มีใครเช็ก**

### 5. จำนวน fragment ต่อ replicon

| | กฎ | โครโมโซม 5 Mb จะได้ |
|---|---|---|
| PlasFlow / PlasClass / geNomad | ∝ ความยาว | หลายร้อย–หลายพัน |
| Deeplasmid | 10 + √(len/20) sublinear | ~510 |
| **เรา** | **cap 8** | 8 |
| PlasmidHunter | 1 ต่อ sequence | 1 |

cap ของเราอยู่ระหว่าง Deeplasmid กับ PlasmidHunter — **ไม่ใช่ของแปลก**

### 6. ความยาว fragment

**เรา 1–100 kb สุ่ม = เหมือน PlasmidHunter เป๊ะ** ซึ่งเป็นตัวที่ใหม่ที่สุด
geNomad ใช้การแจกแจงจริงจาก metagenome (มีเหตุผลดีกว่า แต่ต้องมีคลัง metagenome)
PlasFlow 10 kb คงที่ · PlasClass 4 bins · Deeplasmid 300 bp · PLASMe 200–4000 bp

---

## สรุปตำแหน่งของเรา

### เข้มกว่ามาตรฐาน

1. **แหล่งเดียวกันทั้งสองคลาส** — 2 ใน 7 ตัวเท่านั้นที่ทำ
2. **ANI ≥95%** — เข้มกว่า geNomad ที่ 97% และอีก 5 ตัวไม่มีเลย
3. **assembly ไม่ข้าม split** — ไม่มีใครเช็ก (ตรงกับแนวคิด RC ของ geNomad แต่เราบังคับและวัดผล)
4. **รายงานระดับ replicon ด้วย** — ไม่มีใครทำ
5. **audit gate** — ไม่มีใครมี
6. **พลาสมิดกับโครโมโซมของไอโซเลตเดียวกันอยู่ split เดียวกัน** (gate 8) — ไม่มีใครมี

### หย่อนกว่า หรือยังไม่ได้ทำ

1. **ไม่ได้ตัด provirus ออกจากโครโมโซม** — geNomad ใช้ VirSorter2 + Phigaro + VIBRANT
   prophage ยาว 10–100 kb และหน้าตาไม่เหมือนโครโมโซม → **เป็น label noise ในคลาส negative
   แบบเดียวกับที่ chromid เป็น noise ในคลาส positive** ข้อนี้เรายังไม่ได้แตะเลย
2. **ไม่ได้ตัด phage-plasmid ออกจากพลาสมิด** — geNomad ใช้ CheckV marker
3. **ไม่มี score calibration สำหรับ prior ตอน deploy**
4. **ไม่มีความยาวขั้นต่ำ** — geNomad ตัดที่ 2,000/3,000 bp
5. **RefSeq อย่างเดียว** ไม่มี metagenome

### ข้อที่ต้องระวังเวลาเขียนรายงาน

**เรารับกฎ core gene จาก geNomad มาใช้คนละงานกับที่เขาใช้** ต้นฉบับเขียนว่าใช้เพื่อหา
"chromosome sequences that were **mislabeled as plasmids**" ซึ่งใน PLSDB ส่วนใหญ่คือ
**โครโมโซมทั้งเส้นที่หลุดเข้าไปในฐานข้อมูลพลาสมิด** — งานง่าย

เราเอามาใช้หา **chromid** ซึ่งเป็น replicon รองที่ไม่ใช่โครโมโซมหลัก และวัดได้เองแล้วว่า
มันทำไม่ได้ (ดูผลการวัด 2026-12-10: โครโมโซมหลัก median core=120 · replicon ตัวที่สอง
median=3 · ตัวที่สาม median=0 — chromid กับพลาสมิดได้ 0 เท่ากัน)

geNomad ไม่เคยอ้างว่ากฎนี้หา chromid ได้ **ข้อจำกัดนี้เป็นของเรา ไม่ใช่ของเขา**

---

## แหล่งอ้างอิง — แยกตามว่าอ่านอะไรได้จริง

ระดับความมั่นใจ: **[โค้ด]** อ่านไฟล์ต้นฉบับ · **[ข้อความ]** อ่าน Methods คำต่อคำ ·
**[สรุป]** ได้จากสรุปของเครื่องมือค้นหา ยังไม่ได้ยืนยันกับต้นฉบับ · **[ปิด]** เปิดไม่ได้

### PlasFlow — **[โค้ด]** อ่านสคริปต์ได้ทั้ง pipeline

- repo: https://github.com/smaegol/PlasFlow
- สคริปต์ทั้งหมด: https://github.com/smaegol/PlasFlow/tree/master/scripts
- repo คู่: https://github.com/smaegol/PlasFlow_processing
- ไฟล์ที่อ่านจริง (raw):
  - [`get_refseq_genomes_complete.sh`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/get_refseq_genomes_complete.sh) — การดึงจาก RefSeq
  - [`get_refseq_genomes_complete_get_download_links.R`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/get_refseq_genomes_complete_get_download_links.R) — เลือก 1 genome/species
  - [`generate_fragments_for_training.R`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/generate_fragments_for_training.R) — **ตัวเลข coverage 0.75 / 0.05 อยู่ในไฟล์นี้**
  - [`PlasFlow_train.py`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/PlasFlow_train.py) — **`train_test_split` ระดับ fragment อยู่ในไฟล์นี้**
  - [`PlasFlow_preprocessing.sh`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/PlasFlow_preprocessing.sh) · [`create_annotation_of_data.R`](https://raw.githubusercontent.com/smaegol/PlasFlow/master/scripts/create_annotation_of_data.R)
- ยังไม่ได้อ่าน: `get_refseq_catalog_filter.sh`, `process_downloaded_genomes_get_accessions.R`,
  `filter_sequences_by_length.pl` — สองตัวแรกคือที่ที่กฎ map พลาสมิด/โครโมโซม และ dedup
  ระดับ accession น่าจะอยู่ **ถ้าจะอ้างเรื่อง dedup ของ PlasFlow ต้องอ่านสองไฟล์นี้ก่อน**

### PlasClass — **[โค้ด]** อ่าน train.py ได้ · **[สรุป]** ตัวเลขในเปเปอร์ยังไม่ยืนยัน

- repo: https://github.com/Shamir-Lab/PlasClass
- **ไฟล์เทรนจริงอยู่ที่ [`plasclass/train.py`](https://raw.githubusercontent.com/Shamir-Lab/PlasClass/master/plasclass/train.py)**
  ไม่ใช่ `train.py` ที่ root (404)
- เปเปอร์ PMC ติด reCAPTCHA → **ตัวเลข 13,491 chromosome และ PLSDB v.2018_12_05
  มาจากสรุปของเครื่องมือค้นหา ยังไม่ยืนยัน** ถ้าต้องอ้างให้เปิด
  https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1007781 (ยังไม่ได้ลอง)
- หน้าแล็บ: https://acgt.cs.tau.ac.il/plasclass/

### PLASMe — **[โค้ด]** repo ได้ · **[ข้อความ/สรุป]** เปเปอร์ได้บางส่วน

- repo: https://github.com/HubertTang/PLASMe
- [`PLASMe_db.py`](https://raw.githubusercontent.com/HubertTang/PLASMe/main/PLASMe_db.py) — สคริปต์โหลดฐานข้อมูล
- เปเปอร์: https://academic.oup.com/nar/article/51/15/e83/7221340
  **อ่านคำต่อคำได้แค่ ~40,000 ตัวอักษรแรก ส่วนกลางเป็นสรุป** →
  ตัวเลข 26,451/3,530 (train) และ 6,674/475 (test) อยู่ในส่วนที่เป็นสรุป
- ฐานข้อมูล 12.4 GB: https://zenodo.org/record/8046934
- **ยังไม่ได้อ่าน supplement ซึ่งมี Table S4 = วันที่ตัด temporal split ราย order**:
  https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/nar/51/15/10.1093_nar_gkad578/1/gkad578_supplemental_file.pdf

### PlasmidHunter — **[ข้อความ]** อ่าน Methods คำต่อคำได้

- เปเปอร์: https://academic.oup.com/bib/article/25/4/bbae322/7709071
  **อ่าน Results + Methods ได้ครบ ตัวเลขทุกตัวในเอกสารนี้มาจากที่นั่น**
- Zenodo (สคริปต์ + benchmark data 151 MB): https://zenodo.org/records/10433596
- repo ที่เปเปอร์อ้าง: https://github.com/tianrenmaogithub/PlasmidHunter — **ยังไม่ได้เปิด**
  (`github.com/tianrm/PlasmidHunter` ที่ลองก่อนคือ 404 ชื่อผิด)
- Europe PMC open access: https://europepmc.org/article/MED/38960405 (PMC11770376)
- FigShare: https://doi.org/10.6084/m9.figshare.25106219.v1

### Deeplasmid — **[ข้อความ]** ได้ส่วนต้น · **[สรุป]** ส่วนกลาง

- repo: https://github.com/wandreopoulos/deeplasmid
- เปเปอร์: https://academic.oup.com/nar/article/50/3/e17/6454267
  ตัวเลขแหล่งข้อมูลกับ "balanced set of 6 × 10⁵" อ่านคำต่อคำได้
  **แต่ 6-fold CV และ test set 3,280 scaffold จาก IMG มาจากสรุป ยังไม่ยืนยัน**
- ข้อมูลเทรน (ยังไม่ได้โหลด): https://portal.nersc.gov/dna/microbial/assembly/deeplasmid/

### geNomad — **[ข้อความ]** อ่าน Methods เต็มคำต่อคำ

- **เส้นทางที่ใช้ได้จริง** (PMC และ Nature ติด captcha/paywall ทั้งคู่):
  https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11324519/fullTextXML
- repo: https://github.com/apcamargo/genomad
- เอกสาร: https://portal.nersc.gov/genomad/
- โค้ดที่เปเปอร์อ้างถึงโดยตรง:
  - คำนวณ AAI: https://github.com/apcamargo/bioinformatics-snakemake-pipelines/tree/main/contig-aai-pipeline
  - คำนวณ ANI: https://bitbucket.org/berkeleylab/checkv/src/master/scripts/anicalc.py
- ฐานข้อมูล: Zenodo record 14886553

### Platon — **[ปิด]** เปเปอร์เปิดไม่ได้

- repo: https://github.com/oschwengers/platon
- เปเปอร์ **403 Forbidden**: https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000398
- **ทุกอย่างเรื่อง Platon ในเอกสารนี้มาจาก README เท่านั้น** จำนวนลำดับ การ dedup และ
  การแบ่ง split ยังไม่รู้ ถ้าจะอ้างต้องหาทางเปิดเปเปอร์ก่อน

### MOB-suite — **[โค้ด]** README เท่านั้น

- repo: https://github.com/phac-nml/mob-suite
- ฐานข้อมูล: https://zenodo.org/records/10304948
- **threshold ของ Mash ไม่พบใน README** มีแต่ชื่อฟิลด์ `primary_dist` / `secondary_dist`
  ถ้าจะอ้างตัวเลขต้องไปดูเปเปอร์ 2018/2020 หรือโค้ด MOB-cluster
