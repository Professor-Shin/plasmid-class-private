# แผนออกแบบชุดข้อมูลรอบใหม่ (v2)

> ## ⚠️ สถานะ: **ยังไม่ลงมือ — เป็นบันทึกการตัดสินใจเท่านั้น**
>
> ไฟล์นี้ยังไม่ได้แตะโค้ด config หรือข้อมูลใดๆ ทั้งสิ้น `dataset pipeline1/`,
> `server/`, `baseline/`, `esm2-attention/` ยังเป็นของเดิมทุกไฟล์
>
> บันทึกเมื่อ **2026-12-05** จากการตรวจคุณภาพชุดข้อมูลปัจจุบันและทบทวนวรรณกรรม
>
> **แก้ไข 2026-12-06** — เพิ่ม geNomad (Camargo 2024) เข้าการทบทวนวรรณกรรม และรับ 3 แนวทาง
> ของเขามาแทนข้อเสนอเดิม: เช็ค label ด้วยยีนแกนกลาง (แทน `size_rule`), RC grouping,
> และความยาว fragment จากการกระจายจริง (แทน log-uniform) ดู §3.4 และ §4.3

---

## สารบัญ

1. [ข้อค้นพบแกนกลาง](#1-ข้อค้นพบแกนกลาง)
2. [ผลตรวจคุณภาพชุดข้อมูลปัจจุบัน](#2-ผลตรวจคุณภาพชุดข้อมูลปัจจุบัน)
3. [เปรียบเทียบกับวรรณกรรม](#3-เปรียบเทียบกับวรรณกรรม)
4. [การตัดสินใจที่ตกตะกอนแล้ว](#4-การตัดสินใจที่ตกตะกอนแล้ว)
5. [Pipeline ใหม่ — รันบนเซิร์ฟเวอร์เท่านั้น](#5-pipeline-ใหม่--รันบนเซิร์ฟเวอร์เท่านั้น)
6. [ตัวเลขที่คาด](#6-ตัวเลขที่คาด)
7. [ยังไม่ตัดสิน](#7-ยังไม่ตัดสิน)
8. [ลำดับลงมือ](#8-ลำดับลงมือ)
9. [ภาคผนวก — วิธี reproduce ตัวเลขในไฟล์นี้](#9-ภาคผนวก--วิธี-reproduce-ตัวเลขในไฟล์นี้)

---

## 1. ข้อค้นพบแกนกลาง

**ปัญหาไม่ได้อยู่ที่โมเดล แต่อยู่ที่การออกแบบชุดข้อมูลและหน่วยที่ใช้วัด**

หลักฐานที่หนักที่สุด — PlasmidHunter เครื่องมือเดิม weights เดิม ไม่ได้เทรนใหม่:

| | ค่า |
|---|---|
| เปเปอร์ตัวเองรายงาน | accuracy **97.6%** |
| บน test set ของเรา — ระดับ fragment | MCC **0.18** |
| บน test set ของเรา — ระดับ replicon | MCC **0.91** |

ตัวเลขขยับ **0.73 MCC** จากการเปลี่ยนแค่ว่าข้อมูลหน้าตาแบบไหนและวัดที่หน่วยไหน
โดยที่โมเดลไม่ได้เปลี่ยนอะไรเลย

**ผลที่ตามมา 2 อย่าง**

1. อธิบายได้ว่าทำไมตัวเลขเราต่ำ — ไม่ใช่เพราะโมเดลแย่
2. เป็นช่องว่างทางวิชาการของงานนี้ (ตอบคำถาม I1 ใน `QUESTIONS-FOR-EXPERT.md`):
   **ตัวเลขที่รายงานกันในวงการนี้ถูกกำหนดโดยการออกแบบชุดข้อมูลมากกว่าโดยคุณภาพโมเดล
   และยังไม่มีใครวัดเรื่องนี้อย่างเป็นระบบ**

---

## 2. ผลตรวจคุณภาพชุดข้อมูลปัจจุบัน

ชุดข้อมูลที่ตรวจ: `dataset pipeline1/data/dataset_mixed/` (112,929 fragments / 908 replicons / 500 assemblies)

### 2.1 สิ่งที่ผ่าน — ความสะอาดไม่ใช่ปัญหา

- fragment ที่มี non-ACGT: **11 จาก 112,929** (0.01%) สัดส่วนสูงสุด 0.02%
- `fragment_id`, `replicon_id`, `cluster_id` ซ้ำข้าม split: **0 รายการ**
- ไม่มี fragment สั้นกว่าที่ขอ
- สัดส่วน split ตรงเป้า: 0.6999 / 0.1501 / 0.1500

pipeline ทำงานถูกต้องตามที่ออกแบบ ปัญหาอยู่ที่การออกแบบ ไม่ใช่การ implement

### 2.2 หน่วยวัดทำให้ตัวเลขดูแย่เกินจริง

positive rate ระดับ fragment = 2.5–2.8% แต่ระดับ replicon = **42%**

| โมเดล | MCC (fragment) | MCC (replicon) |
|---|---|---|
| esm2+gc+ori (best) | 0.21 | **0.78** |
| zou balanced | 0.22 | **0.81** |
| kmer5 | 0.19 | 0.65 |
| PlasmidHunter | 0.18 | **0.91** |

imbalance 1:35 มาจากการ fragment ไม่ใช่ชีววิทยา — โครโมโซม 4 Mbp แตกเป็น ~190 ชิ้น
พลาสมิดมัธยฐาน 64 kbp แตกเป็น 4 ชิ้น

**หมายเหตุที่ต้องจำ:** ที่ระดับ replicon โมเดล ESM-2 ของเรา (0.78) **แพ้** k-mer baseline
ของ Zou (0.81) และแพ้ PlasmidHunter (0.91) — อันนี้ไม่ใช่ปัญหา dataset แต่เป็นสัญญาณว่า
ESM-2 pipeline เองยังไม่คุ้ม compute

### 2.3 Strain leakage ข้าม split — ข้อบกพร่องที่ร้ายแรงที่สุด

`step06_split.py` แบ่งที่ระดับ cluster ของ replicon โดย `keep_assembly_together: false`
→ โครโมโซมกับพลาสมิดของเชื้อตัวเดียวกันตกคนละ split

- **112 จาก 500 assembly** กระจายข้าม split
- **90% ของ plasmid fragment ใน test (373/416)** มาจากไอโซเลตที่โครโมโซมของมันอยู่ใน train

ไม่ใช่ label leakage ตรงๆ แต่**กดประสิทธิภาพลง**: โมเดลเห็นโครโมโซมของสายพันธุ์ X เป็น
class 0 ตอนเทรน แล้วตอนเทสต์ถูกถามว่าพลาสมิดของสายพันธุ์ X เดียวกันเป็น class 1
พลาสมิดเล็กมักปรับ composition เข้าหาโฮสต์อยู่แล้ว → supervision ขัดกันเอง

ซ้ำร้าย ไม่สมมาตรระหว่าง split:

| split | assembly ที่มีพลาสมิด และมีโครโมโซมโฮสต์อยู่ split เดียวกัน |
|---|---|
| train | 101/141 = **72%** |
| validation | 7/46 = 15% |
| test | 4/46 = **9%** |

### 2.4 สัญญาณ GC พลิกทิศระหว่าง train กับ test

ระดับ fragment:

| split | GC พลาสมิด | GC โครโมโซม | Cohen's d | AUC (GC เดี่ยว) |
|---|---|---|---|---|
| train | 0.5596 | 0.5805 | **−0.175** | 0.428 |
| test | 0.6016 | 0.5908 | **+0.097** | 0.495 |

ทิศกลับด้าน → โมเดลที่เรียนจาก train ว่า "GC ต่ำ = พลาสมิด" ทำนายผิดอย่างเป็นระบบบน test
นี่คือคำอธิบายของ `gc_only` ที่ได้ MCC = **−0.0145** (ติดลบ)

ระดับ replicon (ตัด pseudo-replication): train −0.0281 (p=0.003, มีนัยสำคัญ) /
validation +0.0083 (p=0.722) / test −0.0145 (p=0.467)
→ สัญญาณ GC มีจริงใน train แต่ **ไม่ generalize**

### 2.5 องค์ประกอบ taxonomy ระหว่าง split ต่างกันมาก

- Total variation distance ของสัดส่วน genus ระหว่าง train/test = **0.639**
- **25.7% ของ fragment ใน test** มาจาก genus ที่ไม่เคยเห็นใน train
- Sorangium 0.80% (train) → 7.36% (test) · Micromonospora 2.26% → 0%
- 9 genus พบพลาสมิดใน test แต่ไม่เคยเห็นพลาสมิดของ genus นั้นใน train

### 2.6 Positive class ถูกครอบงำโดย megaplasmid

| ขนาดพลาสมิด | replicons | fragments | % ของ positive |
|---|---|---|---|
| <10 kb | 70 | 93 | 3.0% |
| 10–50 kb | 103 | 274 | 8.9% |
| 50–100 kb | 58 | 242 | 7.9% |
| 100–500 kb | 120 | 1,320 | **42.9%** |
| >500 kb | 30 | 1,146 | **37.3%** |

80% ของ positive fragment มาจาก replicon > 100 kb และ 37% จาก > 500 kb (ใหญ่สุด 1.9 Mbp)
ซึ่งคือ chromid/megaplasmid ที่ composition ใกล้โครโมโซมและ label กำกวมในตัวมันเอง

กลับกัน พลาสมิดเล็ก <10 kb (ColE1, rolling-circle — จำแนกง่ายและสำคัญทางคลินิก)
มีแค่ 3% ของ positive fragment ทั้งที่เป็น 19% ของจำนวน replicon

### 2.7 Effective sample size เล็กกว่าที่ตัวเลขบอกมาก

test มี plasmid fragment 416 ชิ้น แต่มาจาก replicon อิสระแค่ **54 ตัว** (46 assembly)

- 5 replicon แรก = **42.5%** ของ positive fragment
- replicon ใหญ่สุดตัวเดียว (`GCF_029590555.1_p1`) = 59 fragment = **14.2%**
- สปีชีส์เดียว (*Sphingobium* sp. V4) = 14.9%

→ n ที่ใช้คำนวณความเชื่อมั่นได้จริงคือ ~54 ไม่ใช่ 416
→ **95% CI ของตัวเลขระดับพลาสมิดกว้างประมาณ ±13 จุด**
→ ความต่างระหว่าง variant ESM-2 (MCC 0.19–0.21) อยู่ในระดับ noise ทั้งหมด

### 2.8 Threshold collapse

`zou/full` ใน `baseline/results_mixed/zou_mixed.csv`: MCC = 0, F1 = 0, recall = 0
**แต่** AUROC = 0.88, AUPRC = 0.21 → ไม่ใช่ไม่มีสัญญาณ แต่ threshold 0.5 ใช้ไม่ได้กับ
base rate 2.7% พอ tune แล้วได้ MCC 0.31

---

## 3. เปรียบเทียบกับวรรณกรรม

### 3.1 แหล่งข้อมูลและขนาด

| งาน | พลาสมิดจาก | โครโมโซมจาก | ขนาด train | balance |
|---|---|---|---|---|
| **PLASMe** (Tang 2023) | PLSDB | NCBI | 26,451 + 3,530 | **7.5:1 เอียงไปทางพลาสมิด** |
| **PlasmidHunter** (Tian 2024) | RefSeq complete (37,098 จีโนม) | แหล่งเดียวกัน | 30,000 + 30,000 (75/25 train/val) | 1:1 |
| **PlasClass** (Pellow 2020) | PLSDB v2018_12_05 | prokaryotic genomes | 90,000/คลาส (ช่วงสั้น) | 1:1 |
| **Zou et al.** (2022) | PATRIC | แหล่งเดียวกัน | 10,654 + 10,584 | 1:1 |
| **geNomad** (Camargo 2024) | PLSDB 2020_11_19 + RefSeq archaeal + IMG/M metagenome | **GTDB r202 — 1 จีโนมต่อ family** (2,886 bact + 336 arch) | 41,424 plasmid · 300,990 chrom scaffold · 240,411 virus | 3 คลาส |
| **เรา (ตอนนี้)** | RefSeq complete (500 จีโนม) | แหล่งเดียวกัน | 2,205 + 76,889 | **1:35** |

- PlasmidHunter กับ Zou ดึงสองคลาสจากแหล่งเดียวกัน → ไม่มี source confound
- PLASMe กับ PlasClass เอาพลาสมิดจาก PLSDB แต่โครโมโซมจากที่อื่น → **เสี่ยง source confound**
- PlasmidHunter ใช้ complete genome **37,098** ตัว เราใช้ **500**
- **geNomad ก็แยกแหล่งสองคลาส** (โครโมโซมจาก GTDB / พลาสมิดจาก PLSDB) → มีความเสี่ยง
  source confound เหมือนกัน เขาชดเชยด้วยการล้างข้อมูลหนัก (§3.4) แต่ไม่มี paired isolate
  แบบเรา — **นี่คือจุดที่ดีไซน์เราแข็งกว่าเขา**

### 3.2 การ split และการคุม leakage

| งาน | หน่วย split | วิธี | dereplication |
|---|---|---|---|
| PLASMe | sequence | **temporal** (ก่อนวันตัด = train) | ไม่ต้องใช้ |
| PlasmidHunter | sequence | random | **ไม่พบว่ามี** ⚠️ |
| PlasClass | sequence | สุ่มเอาออก 1/4 | ไม่พบว่ามี |
| Zou et al. | contig | random (subsample 2kb/5kb) | ไม่พบว่ามี |
| **geNomad** | **Relationship Cluster (RC)** — AAI graph + Leiden จน AAI เฉลี่ยในคลัสเตอร์ ≈95%; scaffold จากจีโนมเดียวกัน = RC เดียวกัน | **RC สุ่มเข้า 5 split → leave-one-group-out** | **มี** — MegaBLAST ANI ≥97% ครอบคลุม ≥95% ของตัวสั้น |
| **เรา** | **cluster ของ replicon (MinHash ANI ≥ 0.95)** | greedy quota ต่อ bucket | **มี — เข้มที่สุดใน 4 ตัวแรก** |

→ **ตัวเลขเราไม่ควรเทียบกับของเขาโดยตรง** เพราะเราวัดบนโจทย์ที่ยากกว่าโดยตั้งใจ
เป็นจุดแข็งที่ต้องเขียนให้ชัด ไม่ใช่จุดอ่อนที่ต้องแก้ตัว

### 3.3 กฎ label และหน่วย input

| งาน | กฎ label | โซนกำกวม (chromid) | input unit |
|---|---|---|---|
| PLASMe | annotation | ไม่ระบุ | contig จาก short-read assembly |
| PlasmidHunter | annotation **+ chrom >900 kbp / plasmid <600 kbp** | **ตัดทิ้งทั้งช่วง 600–900 kbp** | ทั้ง sequence (ต้องมี ≥5 unique genes) |
| PlasClass | annotation | ไม่ระบุ | fragment (โมเดลแยกต่อความยาว) |
| Zou et al. | annotation (PATRIC) | ไม่ระบุ | subsample **2 kb หรือ 5 kb** |
| **geNomad** | annotation **+ หลักฐานเชิงยีน** (ดู §3.4) | **ตัดด้วยยีนแกนกลาง ไม่ใช่ขนาด** | fragment จาก **การกระจายความยาว contig จริงของ IMG/M** (floor 3,000 bp; สั้นกว่านั้นใช้ทั้งเส้น) |
| **เรา (ตอนนี้)** | **`assembly_report` ของ NCBI** | **เก็บหมด** (ใหญ่สุด 1.9 Mbp ยังเป็นพลาสมิด) | fragment log-uniform **1–100 kb** |
| **เรา (v2)** | `assembly_report` **+ เช็คยีนแกนกลางแบบ geNomad** | **≥2 single-copy core gene = โครโมโซม** | fragment จากการกระจายจริง + floor, สั้นกว่า floor ใช้ทั้งเส้น |

### 3.4 geNomad ล้าง label ยังไง (ส่วนที่เรารับมาใช้)

geNomad ไม่เชื่อ annotation อย่างเดียว เขาล้างทั้งสองทิศทางด้วยหลักฐานเชิงยีน:

| ล้างอะไรออกจากอะไร | วิธี |
|---|---|
| provirus ออกจากโครโมโซม | VirSorter2 2.2.2 + Phigaro 2.3.0 + VIBRANT 1.2.1 |
| พลาสมิดออกจากโครโมโซม | header มีคำว่า "plasmid" **หรือ** แชร์ยีนกับพลาสมิดใน PLSDB ≥ ครึ่ง |
| **โครโมโซมที่ติดป้ายผิดว่าเป็นพลาสมิด** | Prodigal 2.6.3 (`-m -p meta`) + hmmsearch (`--cut_ga`) กับ **ar122/bac120 ของ GTDB** → **scaffold ที่มี single-copy core gene ≥2 ตัว ตัดทิ้งจากฝั่งพลาสมิด** |
| phage-plasmid และ scaffold ไวรัส | viral hallmark HMM (VirSorter2) + marker ของ CheckV 1.0 → ตัดถ้ามี hallmark ใดๆ หรือ viral markers ≥ 0.5 × host markers |

**กฎยีนแกนกลางคือตัวที่เรารับมา** — มันตอบคำถาม chromid (Q4) ได้ดีกว่ากฎขนาด เพราะถาม
ว่า "replicon นี้พกยีนแกนกลางของแบคทีเรียหรือเปล่า" แทนที่จะถามว่า "ยาวเท่าไหร่"
*Candidatus* Portiera ที่ 358 kb จึงรอด ส่วน chromid ของ *Burkholderia* ถูกจับได้

ส่วนอื่นของ pipeline เขา:

- **RC ทำสองหน้าที่** — (1) ห้ามแยก RC ข้าม split (2) **ถ่วงน้ำหนักให้ทุก RC มีน้ำหนักรวมเท่ากัน**
  แทนการทิ้งข้อมูล · ได้ 32,134 plasmid RCs
- **ความยาว fragment** — สร้าง empirical distribution จาก IMG/M metagenome สาธารณะทั้งหมด
  (ณ 11 ก.ย. 2021) ตัดที่ขั้นต่ำ 3,000 bp แล้วสุ่มความยาวจากการกระจายนั้น
  **sequence ที่สั้นกว่า 3,000 bp ปล่อยไว้ทั้งเส้น ไม่ตัด**
- **รายงานผลแยกตาม AAI ต่อ train set** และแยกตาม marker frequency — วัดความสามารถ
  generalize เป็นแกนต่อเนื่อง ไม่ใช่ตัวเลขเดียว
- **score calibration** — สร้าง artificial community 1,000,000 ชุดที่สัดส่วนคลาสต่างกัน
  ใช้ isotonic regression + feedforward NN ปรับคะแนนตามองค์ประกอบของตัวอย่างที่วิเคราะห์

### 3.5 ผลของ base rate ต่อตัวเลข

สมมติโมเดลมี sensitivity = specificity เท่ากัน:

| sens=spec | ที่ 1:1 (เปเปอร์) | ที่ 1:2.5 (ของใหม่) | ที่ 1:36 (ของเราตอนนี้) |
|---|---|---|---|
| 0.976 | MCC 0.952 · prec 0.976 | MCC 0.942 · prec 0.943 | **MCC 0.712 · prec 0.533** |
| 0.950 | MCC 0.900 · prec 0.950 | MCC 0.882 · prec 0.885 | **MCC 0.558 · prec 0.348** |
| 0.900 | MCC 0.800 · prec 0.900 | MCC 0.770 · prec 0.785 | **MCC 0.399 · prec 0.185** |

โมเดลเดียวกัน คุณภาพเท่ากันเป๊ะ ย้ายจาก 1:1 ไป 1:36 → MCC ร่วงจาก 0.95 เหลือ 0.71
precision ร่วงจาก 0.98 เหลือ 0.53

### 3.6 ยังไม่ยืนยัน — ต้องเปิด full text ก่อนเขียนลงเปเปอร์

1. **Zou et al.** — PLOS กับ PubMed เขียนสลับกันว่า 10,584 เป็นโครโมโซมหรือพลาสมิด
2. **PlasmidHunter** — ไม่พบว่ามี dereplication ระหว่าง train/test จริงหรือไม่
   ควรเปิด methods ใน PMC11770376 ยืนยัน (ถ้าไม่มีจริง = ประเด็นวิจารณ์ได้ตรงๆ)
3. **PlasClass** — วิธีสุ่ม fragment ต่อความยาว และวิธี filter genome ฝั่งแบคทีเรีย

### 3.7 อ้างอิง

- PLASMe — Tang et al. 2023, *Nucleic Acids Res* 51(15):e83, doi:10.1093/nar/gkad578
- PlasmidHunter — Tian et al. 2024, *Brief Bioinform* 25(4):bbae322, doi:10.1093/bib/bbae322
- PlasClass — Pellow et al. 2020, *PLoS Comput Biol* 16(4):e1007781
- Zou et al. 2022, *PLoS ONE* 17(12):e0279280
- PLSDB 2025 — *Nucleic Acids Res* 53:D189–D196, doi:10.1093/nar/gkae1095 (72,360 records, ดึงจาก NCBI 31/05/2024)
- IMG/PR — *Nucleic Acids Res* 52:D164 (699,973 plasmids, มี metagenome-derived)
- COMPASS — 12,084 complete plasmids, 1,571 species
- PlasmidScope — 852,600 plasmids จาก 10 repository
- **geNomad** — Camargo et al. 2024, *Nature Biotechnology* 42(8):1303–1312,
  doi:10.1038/s41587-023-01953-y · open access ที่ PMC11324519

---

## 4. การตัดสินใจที่ตกตะกอนแล้ว

### 4.1 แก้ข้อบกพร่องที่วัดเจอ

| ประเด็น | ตัดสินใจ | เหตุผลที่วัดได้ |
|---|---|---|
| Strain leakage | `keep_assembly_together: true` | 112/500 assembly ข้าม split, 90% ของ test plasmid fragment มีโฮสต์ใน train |
| ไม่สมมาตร train/test | split ที่ระดับ isolate cluster | โฮสต์อยู่ split เดียวกัน: train 72% แต่ test 9% |
| Taxonomic shift | `stratify_by: [genus, size_class, source]` + gate `TVD < 0.15` | TVD ตอนนี้ 0.639, test 25.7% จาก genus ที่ไม่เคยเห็น |
| Class imbalance | **fragment cap K=8** (ไม่ใช่ size rule ไม่ใช่ rebalance ไม่ใช่ RC weighting) | 1:35.7 → 1:2.5 และ megaplasmid 37.3% → 14.1% ด้วยปุ่มเดียว · เลือก cap แทน RC weighting เพราะ **ลด GPU ลงครึ่งหนึ่ง** ส่วน weighting ไม่ลด |
| **ความยาว fragment** | **การกระจายจริงของ contig จาก metagenome** แทน log-uniform 1–100 kb · replicon ที่สั้นกว่า floor ใช้ทั้งเส้นเป็น 1 fragment | แบบ geNomad — สมจริงกับการใช้งานและมีเหตุผลรองรับหนักกว่า "ไม่ให้สเกลไหนได้เปรียบ" · กฎ "สั้นกว่า floor ใช้ทั้งเส้น" ทำให้พลาสมิดเล็ก (เล็กสุด 1,119 bp) ไม่หายไปอีก |
| Effective n เล็ก | 500 → **5,000 assemblies** | test plasmid replicon 54 → ~570, CI ±13.3 → ±4.2 |
| Megaplasmid ครอง | quota ตามขนาด + cap | top-5 replicon = 42.5% ของ positive, ตัวเดียว 14.2% |
| หน่วยวัด | **replicon เป็นตัวหลัก** fragment เป็นตัวรอง | MCC 0.21 → 0.78 โดยไม่แตะโมเดล |
| Threshold | เลือกจาก validation เสมอ + รายงาน AUPRC เทียบ base rate | `zou/full` MCC 0 ทั้งที่ AUROC 0.88 |

**ผลของ fragment cap K (คำนวณจากข้อมูลจริง):**

| cap K | chrom frags | plasmid frags | pos rate | imbalance |
|---|---|---|---|---|
| ไม่จำกัด (ตอนนี้) | 109,854 | 3,075 | 0.027 | 1:35.7 |
| 20 | 10,526 | 2,484 | 0.191 | 1:4.2 |
| **8** | **4,215** | **1,706** | **0.288** | **1:2.5** |
| 4 | 2,108 | 1,119 | 0.347 | 1:1.9 |

### 4.2 การติดป้าย

| ประเด็น | ตัดสินใจ | เหตุผล |
|---|---|---|
| แหล่ง label | **คงเดิม** — `assembly_report` ของ NCBI | **99.4% (904/909)** มาจากตรงนี้อยู่แล้ว เข้มกว่าทั้ง 4 เปเปอร์ที่อ่าน defline/db field |
| กฎขนาดแบบ PlasmidHunter | **ไม่ใช้** | ทำให้ imbalance **แย่ลง** 1:35.7 → **1:51.9** และตัดโครโมโซม endosymbiont จริงทิ้ง |
| **chromid / label ขัดกัน** | **เช็คยีนแกนกลางแบบ geNomad** — Prodigal + hmmsearch กับ ar122/bac120, **≥2 single-copy core gene = โครโมโซม** | ใช้หลักฐานชีววิทยาแทนเส้นแบ่งขนาด · **แทนที่ข้อเสนอ `size_rule` เดิม** (ตัดสิน 2026-12-06) |
| ขอบเขตการล้าง | **เอาแค่ core-gene check** ไม่เอา VirSorter2/VIBRANT/Phigaro/CheckV | input เราเป็น RefSeq Complete Genome ที่ NCBI curate แล้ว ไม่ใช่ MAG/metagenome แบบ geNomad — ได้ ~80% ของประโยชน์ด้วย ~20% ของงาน |
| ความเชื่อมั่น label | `gold / silver / bronze` | เทรนด้วย gold+silver, วัด headline ด้วย **gold เท่านั้น** |

**หลักฐานว่าทำไมไม่ใช้กฎขนาด** — ทดลองกับข้อมูลจริงแล้ว:

| นโยบาย | fragments | positive | imbalance | จาก >500kb | test plasmid replicons | กระจุกสูงสุด |
|---|---|---|---|---|---|---|
| **A.** ของเราตอนนี้ | 112,929 | 3,075 | 1:35.7 | 37.3% | 54 | 14.2% |
| **B.** + กฎขนาด PlasmidHunter | 111,855 | 2,116 | **1:51.9** ❌ | 8.8% | 50 | 8.1% |
| **C.** ของเรา + cap K=8 | 5,921 | 1,706 | **1:2.5** ✅ | 14.1% | **54** | **3.4%** |
| **D.** กฎขนาด + cap K=8 | 5,714 | 1,530 | 1:2.7 | 4.2% | 50 | 4.0% |

กฎขนาดตัด replicon แค่ 2.9% (26/908) แต่ตัด **plasmid fragment ไป 31.2%** (959/3,075)
เพราะพลาสมิดที่โดนตัดคือพวกใหญ่ที่สุดซึ่งผลิต fragment เยอะที่สุด ขณะที่ฝั่งโครโมโซมแทบไม่เสียอะไร
— มันได้ผลกับ PlasmidHunter **เพราะเขา rebalance เป็น 1:1 ทีหลัง** กฎขนาดไม่ใช่ตัวแก้ปัญหา
แต่เป็นขั้นหนึ่งใน pipeline ที่มี rebalance เป็นตัวทำงานจริง

**และกฎขนาดตัดชีววิทยาจริงทิ้ง** — โครโมโซม 4 ตัวที่จะถูกตัด:

| replicon | ขนาด | เป็นอะไรจริงๆ |
|---|---|---|
| *Candidatus* Portiera aleyrodidarum | 358 kb | **โครโมโซมจริง** — endosymbiont จีโนมเล็กตามธรรมชาติ |
| *Candidatus* Kinetoplastidibacterium galati | 822 kb | **โครโมโซมจริง** — endosymbiont เช่นกัน |
| *Trinickia violacea* chromosome 3 | 105 kb | **น่าสงสัย** — assembly มี chr1 4,776 kb + chr2 3,695 kb อยู่แล้ว |
| *Burkholderia multivorans* chromosome 3 | 816 kb | **chromid แท้** — Bcc มี 3 replicon คลาสสิก |

จับถูก 2 จับผิด 2 → แลก label noise กับ sampling bias ซึ่งแพงสำหรับงานที่อยากเคลม generalize กว้าง (G1/G2)

### 4.3 ทำไมไม่ลอก geNomad ทั้งหมด

รับมา 3 ข้อ ทิ้ง 4 ข้อ — เหตุผลเชิงโครงสร้าง:

**1. input ของเราสะอาดกว่า** geNomad ใช้ GTDB MAGs + metagenome ซึ่งมี provirus ปนและ bin
contaminate จึงต้องใช้ VirSorter2 + Phigaro + VIBRANT + CheckV เราใช้ RefSeq Complete Genome
ที่ NCBI curate แล้ว (99.4% ของ label มาจาก `assembly_report`) — ความสกปรกที่เขาต้องล้าง เราไม่มี

**2. เขาแยกแหล่งสองคลาส เราไม่แยก** โครโมโซมของเขามาจาก GTDB พลาสมิดมาจาก PLSDB
เขาจึง subsample ระดับ family ได้โดยไม่กระทบจำนวนพลาสมิด — แต่นั่นคือ source confound
**paired isolate ของเราเป็นจุดแข็งที่เขาไม่มี** ลอกทั้งดุ้นคือทิ้งข้อได้เปรียบนี้

**3. เขาทำเครื่องมือ 3 คลาสเพื่อ deploy เราทำงานศึกษา 2 คลาส** marker DB 227,897 profiles,
score calibration, การรองรับไวรัส เป็นโครงสร้างของผลิตภัณฑ์ คำถามวิจัยเราไม่ต้องใช้

| | ไอเดีย | ตัดสิน | เหตุผล |
|---|---|---|---|
| ✅ | เช็ค label ด้วยยีนแกนกลาง (เวอร์ชันย่อ) | **รับ** | แทน `size_rule` · ดู §4.2 |
| ✅ | RC grouping สำหรับ split | **รับ** | = `keep_assembly_together: true` ที่จะทำอยู่แล้ว · ฟรี |
| ✅ | ความยาว fragment จากการกระจายจริง | **รับ** | ผู้ใช้ยอมรับต้นทุนการรันใหม่แล้ว เพราะจะขยาย dataset อยู่แล้ว (2026-12-06) |
| ❌ | ถ่วงน้ำหนัก RC แทน cap K=8 | ไม่รับ | เก็บ fragment ครบ = **ไม่ลด GPU** ส่วน cap เหลือ ~59k ชิ้น = GPU ครึ่งเดียว ซึ่งคือปัญหาจริงของเรา |
| ❌ | 5-fold CV | ไม่รับ | **เทรน 5 เท่า** (40 → 200 รอบ) และ `22_esm_train.sh` resume ไม่ได้ · ขยาย dataset 500→5,000 ให้ CI ±4.2 ถูกกว่า 5-fold ที่ให้ ~±6 — **เป็นของทดแทนกัน ไม่ใช่ของเสริมกัน** |
| ❌ | score calibration | ไม่รับ | เป็นฟีเจอร์ของเครื่องมือที่ปล่อยใช้จริง · รายงาน AUPRC + tuned threshold พอ |
| ❌ | subsample ระดับ family | ไม่รับ | **ติดลบ** — เรามีพลาสมิดแค่ 381 ตัว ระดับ family จะยิ่งน้อยลง |

ข้อ 1–3 ของตารางนี้ควรเขียนลงรายงานเป็นเหตุผล ไม่ใช่ข้อแก้ตัว โดยเฉพาะเรื่อง paired isolate

### 4.4 Multi-source

| ประเด็น | ตัดสินใจ | เหตุผล |
|---|---|---|
| ลำดับความสำคัญ | **ขยาย RefSeq ก่อน แล้วค่อยเพิ่มแหล่ง** | คอขวดคือ subsampling (500 จาก 66,230) ไม่ใช่จำนวนแหล่ง |
| กับดักหลัก | `require_host_chromosome: true` + adversarial source audit (gate AUC < 0.70) | ถ้า positive จาก PLSDB + negative จาก RefSeq โมเดลเรียน "มาจากฐานไหน" แทนชีววิทยา |

**บทบาทแต่ละแหล่ง** — ไม่ใช่ "รวมทุกอย่างเข้าด้วยกัน" แต่ให้แต่ละแหล่งทำหน้าที่ต่างกัน:

| แหล่ง | บทบาท | ข้อควรระวัง |
|---|---|---|
| RefSeq complete genomes | **แกนหลัก** — แหล่งเดียวที่ให้ chromosome+plasmid จากไอโซเลตเดียวกัน | เอนเอียงไปทางเชื้อเพาะเลี้ยงได้/สำคัญทางคลินิก |
| PLSDB 2025 | metadata (mobility, Inc, AMR) + positive ที่กู้โฮสต์ได้ | ดึงจาก NCBI → **ทับซ้อน RefSeq สูงมาก** ต้อง dedup |
| COMPASS | positive คุณภาพสูงสำหรับ eval | เล็กและเก่ากว่า (2020) |
| IMG/PR | **ชุดทดสอบ out-of-distribution** (metagenome) | ส่วนใหญ่เป็น prediction → label bronze |
| GenBank GCA | negative ที่ไม่ใช่ RefSeq | คุณภาพ assembly ต่ำกว่า |

**Canonical schema** ที่ทุกแหล่งต้องแปลงมาเป็น:

```yaml
replicon_record:
  replicon_id            # <source>:<native_id>
  sequence_sha256        # normalized uppercase — dedup ชั้น 1
  length, topology
  label                  # chromosome | plasmid | chromid | unknown
  label_evidence         # assembly_report | defline | source_curation | prediction
  label_confidence       # gold | silver | bronze
  source_id, source_version, source_record_id, also_in_sources
  host_assembly, host_biosample, host_taxid, species_taxid, genus
  isolate_complete       # มีทั้งโครโมโซมและพลาสมิดของไอโซเลตนี้ไหม
  mobility_type, inc_group, origin_env   # isolate | metagenome
```

**Dedup 3 ชั้น:**
```
ชั้น 1  exact      : SHA-256 ของซีเควนซ์ normalize แล้ว          → merge
ชั้น 2  crosswalk  : nuccore accession / BioSample ตรงกัน        → merge
ชั้น 3  near-dup   : MinHash ANI ≥ 0.95 (step05 เดิมทำได้แล้ว)   → cluster เดียวกัน
```
precedence: `refseq > compass > plsdb > imgpr`

### 4.5 การประเมินผล — แยกเป็น 3 ชุด

| ชุด | สร้างจาก | ตอบว่า |
|---|---|---|
| `test_iid` | held-out isolate cluster, genus mix ตรงกับ train | ทำงานได้ไหมในเงื่อนไขคุ้นเคย |
| `test_novel_taxon` | **กัน genus ออกตั้งแต่ต้น** (ตั้งใจ ไม่ใช่บังเอิญ) | generalize ไป taxon ใหม่ได้ไหม (G1/G2) |
| `test_metagenome` | IMG/PR metagenome + MAG | ใช้งานจริงได้ไหม (H4/I1) |

ตอนนี้ทั้งสามปนกันในตัวเลขเดียว (25.7% ของ test มาจาก genus ที่ไม่เคยเห็น) → ตีความไม่ได้

### 4.6 Audit gates — build fail ถ้าไม่ผ่าน

```python
GATES = [
  ("ไม่มี assembly ข้าม split",             lambda d: d.cross_split_assemblies == 0),
  ("ไม่มี sequence hash ซ้ำข้าม split",      lambda d: d.cross_split_hashes == 0),
  ("genus mix TVD(train,test) < 0.15",       lambda d: d.genus_tvd < 0.15),
  ("GC effect size ทิศเดียวกันทุก split",    lambda d: same_sign(d.gc_cohens_d)),
  ("test มี plasmid replicon >= 300",        lambda d: d.test_plasmid_replicons >= 300),
  ("ไม่มี replicon เดียวเกิน 5% ของ positive", lambda d: d.max_replicon_share < 0.05),
  ("source ทายไม่ได้: AUC < 0.70",           lambda d: d.source_adv_auc < 0.70),
  ("positive ที่มี host chromosome >= 90%",  lambda d: min(d.host_paired) >= 0.90),
]
```

gate ตัวที่ 4 คือตัวที่จับปัญหา GC พลิกทิศ (§2.4)

### 4.7 Comparability track

`protocol:` knob ผลิตชุดข้อมูลได้ 5 แบบจาก snapshot เดียวกัน:

```yaml
protocol: "strict"   # strict | plasmidhunter | zou | plasme | plasclass

protocols:
  strict:
    split_unit: isolate_cluster
    dereplicate: {ani: 0.95}
    balance: natural
    chromid_policy: separate_stratum
    fragment: {dist: log_uniform, min: 1000, max: 100000, cap_per_replicon: 8}
  plasmidhunter:
    split_unit: sequence
    dereplicate: none
    balance: {plasmid: 30000, chromosome: 30000}
    label_rule: {chromosome_min_bp: 900000, plasmid_max_bp: 600000}
    fragment: whole_replicon
  zou:
    balance: 1:1
    fragment: {dist: fixed, choices: [2000, 5000]}
  plasme:
    split_unit: temporal
    split_date: "2021-01-01"
```

→ ได้ **comparability matrix**: โมเดลเดียวกัน 5 protocol
ความต่างของตัวเลข = ค่าที่วัดได้ของ "dataset design effect"

ต้นทุนเพิ่มน้อยเพราะ stage แพง (`03`–`08`) ใช้ร่วมกัน ต่างกันแค่ `09` (~1 ชม./protocol)

---

## 5. Pipeline ใหม่ — รันบนเซิร์ฟเวอร์เท่านั้น

### 5.1 ทำไมย้ายขึ้นเซิร์ฟเวอร์ทั้งหมด

ของเดิม dataset สร้างบนโน้ตบุ๊ก Windows (`D:\senior project\...` ยังติดอยู่ใน
`reports/pipeline_stages.csv`) แล้วส่งขึ้นด้วย `server/01_sync_from_laptop.sh`
ซึ่งเขียนเหตุผลไว้ว่า **ไม่ rebuild บนเซิร์ฟเวอร์** เพราะ `assembly_summary.txt`
เปลี่ยนทุกสัปดาห์

เหตุผลนั้นถูกตอนนั้น แต่สเกลใหม่ทำให้ทางเดิมเป็นไปไม่ได้ — 66,230 assembly report +
5,000 genome FASTA (~30 GB) + PLSDB/COMPASS/IMG-PR โน้ตบุ๊ก 8 GB ทำไม่ไหว

### 5.2 หลักการ 3 ข้อที่ทำให้ server-only ใช้ได้

1. **Frozen snapshot แทน md5-เทียบ-โน้ตบุ๊ก** — `03` โหลด `assembly_summary.txt` และ
   metadata ทุกแหล่ง**ครั้งเดียว** เก็บลง `$PROJECT/data/sources/<วันที่>/` พร้อม SHA-256
   แล้วทุก stage หลังจากนั้นอ่านเฉพาะสำเนาแช่แข็ง **แน่นกว่าเดิม** เพราะของเดิมพิสูจน์ได้แค่ว่า
   ไฟล์บนเซิร์ฟเวอร์เหมือนบนโน้ตบุ๊ก แต่พิสูจน์ไม่ได้ว่าโน้ตบุ๊กสร้างมันจาก NCBI สถานะไหน
2. **เน็ตเฉพาะ login node** — `probe.txt` §6 ทดสอบเน็ตจาก login node เท่านั้น
   ยังไม่เคยยืนยัน compute node → stage โหลดกับ stage คำนวณต้องแยกเด็ดขาด
3. **ทุก stage resume ได้** — เหมือน `20_esm_embed.sh` ชนกำแพงเวลาแล้ว `sbatch` ซ้ำได้

### 5.3 ข้อจำกัดเครื่องที่ยืนยันจาก probe แล้ว

| ข้อจำกัด | ค่าจริง | ผลต่อดีไซน์ |
|---|---|---|
| เน็ต | login node เท่านั้น (ยืนยัน), compute node **ไม่ทราบ** | แยก stage โหลด/คำนวณ |
| `MaxArraySize` | **1001** (`MaxJobCount` 10000) | test ใหม่ ~750 assemblies ชนเพดาน → ต้อง chunk |
| `/data/project` | เหลือ **914 TB** (ใช้ไป 34%) | พื้นที่ไม่ใช่คอขวด |
| `/data/home` | โควต้าเล็กมาก | `env.sh` export cache ออกไปแล้ว |
| QoS `cpu40h` | 40 CPU / 1 TB / 4 วัน | clustering ขอ 16 CPU ได้ |
| NCBI rate limit | FTP bulk = ไม่จำกัด · E-utilities = 3/s (10/s ถ้ามี API key) | โหลด report ผ่าน FTP ขนานได้ |

### 5.4 ลำดับสคริปต์ — แทรกช่วง `03_`–`09_`

| สคริปต์ | รันที่ไหน | ทรัพยากร | เวลาที่คาด |
|---|---|---|---|
| `03_fetch_sources.sh` | **login node** | 1 cpu + เน็ต | ~15 นาที |
| `04_fetch_reports.sh` | **login node** (`nohup`) | 8–16 workers | ~1–2 ชม. |
| `05_ingest.sh` | sbatch cpu | 8 cpu / 32 GB | ~20 นาที |
| `06_select.sh` | sbatch cpu | 4 cpu / 16 GB | ~5 นาที |
| `07_fetch_fasta.sh` | **login node** (`nohup`) | 6 workers, ~30 GB | ~2–3 ชม. |
| `08_label_qc.sh` 🆕 | sbatch cpu | 16 cpu / 32 GB | ~3–6 ชม. (ประมาณ) |
| `09_cluster_build.sh` | sbatch cpu | 16 cpu / 64 GB | ~3–5 ชม. |

**`08_label_qc.sh` คือขั้นใหม่จาก geNomad** — Prodigal (`-m -p meta`) + hmmsearch (`--cut_ga`)
กับชุด ar122/bac120 ของ GTDB แล้วย้าย replicon ที่มี single-copy core gene ≥2 ตัวไปเป็น
chromosome/chromid ไม่ว่าขนาดเท่าไหร่ ต้องอยู่**หลัง** `07` เพราะต้องใช้ซีเควนซ์จริง
ผลคือโควตาที่ `06` วางไว้อาจขยับเล็กน้อย — ให้รายงานส่วนต่าง ไม่ต้องวนกลับไปเลือกใหม่

> **ผลพลอยได้ที่สำคัญ:** Prodigal ที่รันในขั้นนี้ให้ยีนจริงพร้อมพิกัด ซึ่ง**ใช้ซ้ำแทน
> six-frame translation ใน `esm2/orfs.py` ได้เลย** — ลดกรดอะมิโนที่ต้องผ่าน ESM-2 ลง ~3 เท่า
> (ตอนนี้ฝัง 2.12 G aa ขณะที่โปรตีนจริงมีแค่ ~708 M aa) และปลดล็อกคำถาม H2 เรื่องเทียบ
> attention กับตำแหน่งยีนจริง **ขั้นนี้จึงจ่ายค่า gene calling ครั้งเดียวได้ประโยชน์สองทาง**

```
[login]  03_fetch_sources ── 04_fetch_reports ─┐
[sbatch]                                       └─ 05_ingest ── 06_select ─┐
[login]                                              07_fetch_fasta ──────┘
[sbatch]                       08_label_qc ── 09_cluster_build ── gates
                                                             │
                                                     10_shard ── 11..18 ── 30_report
                                                             └── 20..22 ESM ──┘
```

เรียกด้วย `bash server/submit_all.sh dataset` แบบเดียวกับ `tools` / `esm` ที่มีอยู่

### 5.5 จุดออกแบบสำคัญที่สุด: โหลด report ก่อน → เลือก → ค่อยโหลด FASTA

ของเดิมสุ่ม 500 assembly **ทั้งที่ยังไม่รู้ว่าแต่ละตัวมีพลาสมิดกี่ตัว ขนาดเท่าไหร่**
แล้วค่อยโหลด FASTA → คุมองค์ประกอบชุดข้อมูลไม่ได้เลย นี่คือต้นตอของ §2.5 และ §2.6

ของใหม่ใช้ข้อเท็จจริงว่า `*_assembly_report.txt` มีทั้ง molecule type และ sequence length
ของทุก replicon และหนักแค่ไม่กี่ KB → โหลดครบ 66,230 ตัวก็แค่ ~1 GB
ได้**บัญชี replicon ของ RefSeq ทั้งคลัง**ก่อนโหลด genome สักตัว แล้วค่อย quota-sample
จากข้อมูลครบ แล้วโหลด FASTA เฉพาะ ~5,000 ตัวที่เลือก

กลไกนี้**มีอยู่แล้ว** (`fetch_assembly_report: true` ใน `config.yaml` + โค้ดใน
`step02_download_fasta.py`) → `04` เป็นการแยกโค้ดเดิมออกมา ไม่ใช่เขียนใหม่

### 5.6 ผลกระทบกับสคริปต์เดิม

| สคริปต์ | เกิดอะไรขึ้น |
|---|---|
| `01_sync_from_laptop.sh` | **เลิกใช้** |
| `01b_rebuild_fasta_from_ncbi.py` | **เลิกใช้** (แต่โค้ดจัดการ NCBI API key / rate limit **ย้ายไปใช้ใน 04/07 ได้เลย**) |
| `02_verify_data.sh` | **เปลี่ยนความหมาย** — เทียบกับ snapshot manifest ที่ `03` สร้าง + รัน audit gates |
| `10_shard.sh` | **ต้องปรับ** — ชน `MaxArraySize=1001` ต้องรวมหลาย assembly ต่อ task (`SHARDS_PER_TASK`) |
| `_dataset_facts.py` | ตัวเลข hardcode (116 assemblies, 16,944 fragments) ต้องอ่านจาก manifest |
| `11`–`18`, `20`–`22`, `30` | **ไม่ต้องแก้** — อ่าน `dataset_mixed/` เหมือนเดิม |

### 5.7 ตัวแปรใหม่ใน `env.sh`

```bash
: "${SOURCE_SNAPSHOT:=2026-12-05}"    # แช่แข็ง ทุก stage อ้างค่านี้
: "${TARGET_ASSEMBLIES:=5000}"
: "${FRAG_CAP:=8}"                    # fragment สูงสุดต่อ replicon
: "${DL_WORKERS:=8}"
: "${NCBI_API_KEY:=}"                 # 3/s -> 10/s
: "${NCBI_EMAIL:=}"                   # NCBI ขอไว้ในนโยบาย
: "${SHARDS_PER_TASK:=1}"             # >1 เมื่อชน MaxArraySize
: "${GTDB_MARKERS:=$PROJECT/db/gtdb_markers}"   # ar122 + bac120 HMM สำหรับ 08_label_qc
: "${CORE_GENE_MIN:=2}"               # >= กี่ single-copy core gene ถึงนับเป็นโครโมโซม
: "${FRAG_LEN_DIST:=$SNAPSHOT_DIR/contig_length_dist.npy}"  # การกระจายความยาวจริง
: "${FRAG_LEN_FLOOR:=1000}"           # สั้นกว่านี้ใช้ทั้งเส้น (geNomad ใช้ 3000)
export SNAPSHOT_DIR="$PROJECT/data/sources/$SOURCE_SNAPSHOT"
```

---

## 6. ตัวเลขที่คาด

| | ตอนนี้ | หลังแก้ |
|---|---|---|
| assemblies | 500 | 5,000 |
| plasmid replicons | 381 | ~3,800 |
| **test plasmid replicons** | **54** | **~570** |
| fragments | 112,929 | **~59,000** (น้อยลง) |
| positive rate | 2.7% (1:36) | **~29% (1:2.5)** |
| megaplasmid >500kb share | 37.3% | ~14% |
| 95% CI half-width | ±13.3 จุด | **±4.2 จุด** |
| ESM-2 embedding | 8.79 M ORFs | ~4.6 M (**เร็วขึ้นเท่าตัว**) |

**ข้อมูลต้นทางใหญ่ขึ้น 10 เท่า แต่ fragment น้อยลงและ GPU stage เบาลง** —
เข้ากับ budget ใน `PLAN-expert-comments.md` ได้สบาย

การขยาย RefSeq ให้ผลต่อความเชื่อมั่นแบบนี้:

| assemblies | plasmid replicons | ใน test | 95% CI half-width |
|---|---|---|---|
| 500 (ตอนนี้) | 381 | 54 | ±13.3 |
| 2,000 | ~1,500 | ~216 | ±6.7 |
| **5,000** | ~3,800 | ~570 | **±4.2** |
| 10,000 | ~7,600 | ~1,080 | ±3.0 |

---

## 7. ยังไม่ตัดสิน

1. **compute node ออกเน็ตได้ไหม** — กำหนดรูปร่าง `04`/`07` เช็คด้วยคำสั่งเดียว:
   ```bash
   srun --partition=cpu --time=5 curl -sI https://ftp.ncbi.nlm.nih.gov | head -1
   ```
2. **cap เฉพาะ train หรือทั้งหมด** — เอนไปทาง **train capped / test uncapped
   แล้ววัดที่ replicon** เพื่อรักษา imbalance ธรรมชาติไว้ในชุดทดสอบ
3. **IMG/PR ต้องสมัครบัญชี JGI ไหม** สำหรับ bulk download — กระทบเฉพาะเฟส 4
4. **negative สำหรับ `test_metagenome`** — MAG ที่ label ว่าเป็นโครโมโซมมั่นใจได้แค่ไหน
   ยังเป็นจุดอ่อนของดีไซน์
5. 🆕 **เอาการกระจายความยาว contig จริงมาจากไหน** — geNomad ใช้ IMG/M ทั้งหมด ณ 11 ก.ย. 2021
   เราอาจต้องวัดเองจาก metagenome assembly สาธารณะชุดหนึ่ง หรืออ้างอิงของเขา **ต้องเคลียร์
   ก่อนรัน `09`** เพราะเป็น input ของขั้น fragment
6. 🆕 **floor ของความยาว fragment** — geNomad ใช้ 3,000 bp แต่พลาสมิดเล็กสุดของเราคือ 1,119 bp
   ถ้าใช้ 3,000 จะกลับไปสู่ปัญหาเดิมที่ผู้เชี่ยวชาญทักเรื่อง 5 kb floor **ข้อเสนอ: floor 1,000 bp
   และ replicon ที่สั้นกว่า floor ใช้ทั้งเส้นเป็น 1 fragment** (กฎ "ใช้ทั้งเส้น" มาจาก geNomad)
7. 🆕 **ar122/bac120 ครอบคลุมพอไหม** — ถ้า chromid บางตัวไม่พก core gene เลยก็จะยังถูกนับเป็น
   พลาสมิด ควรวัดว่ากฎนี้จับ chromid ที่เรารู้จักได้กี่ตัว (*Burkholderia* chr3, *Vibrio* chr2)

**เรื่อง chromid** (§4.2) ยังควรคุยกับผู้เชี่ยวชาญ แต่ตอนนี้วิธีตัดสินเปลี่ยนจาก
เส้นแบ่งขนาดเป็น **หลักฐานเชิงยีน** (≥2 single-copy core gene) แล้ว ที่เหลือคือ
จะทำอะไรกับ replicon ที่เข้าข่าย — ข้อเสนอคือรายงาน 3 แบบ (รวม chromid เป็นพลาสมิด /
ตัดออก / แยกคลาสที่สาม) แล้วให้**ความต่างของสามตัวเลขเป็นคำตอบเชิงปริมาณ**
ซึ่งดีกว่ารอให้ฟันธง

---

## 8. ลำดับลงมือ

> **แก้ไข 2026-12-06** — เดิมแยกเฟส 1 (แก้ข้อบกพร่องบน 500 assemblies) ออกจากเฟส 2
> (ขยายเป็น 5,000) เพราะเลี่ยงการรันใหม่ ผู้ใช้ยืนยันแล้วว่ารับต้นทุนการรันใหม่ได้
> **สองเฟสจึงยุบรวมเป็นรอบ rebuild เดียว** — ไม่มีเหตุผลที่จะแก้ split บน 500 แล้วทิ้งทีหลัง

| เฟส | ทำอะไร | แหล่งใหม่ | แรง | ได้อะไร |
|---|---|---|---|---|
| **0** 🆕 | เตรียมของที่ขั้นใหม่ต้องใช้: Prodigal + HMMER ใน env, โหลด HMM ar122/bac120 ของ GTDB, หาการกระจายความยาว contig จริง (§7 ข้อ 5) | ไม่ | ~1–2 วัน | ปลดบล็อก `08_label_qc` และขั้น fragment |
| **1+2** | **rebuild เดียวจบ** — ขยาย 500 → 5,000 ด้วย quota sampling · `keep_assembly_together: true` · core-gene label check · cap K=8 · ความยาว fragment จากการกระจายจริง · eval 3 ชุด · audit gates | ไม่ | ~2–3 วัน + โหลดข้ามคืน | CI ±13 → ±4 · แก้ strain leakage · chromid มีนโยบาย · พลาสมิดเล็กกลับเข้าชุดข้อมูล |
| **3** | PLSDB + COMPASS (เฉพาะที่กู้ host ได้) + metadata + source adversarial audit | ใช่ | ~3–5 วัน | ความหลากหลาย, stratify ตาม mobility/Inc |
| **4** | IMG/PR เป็น `test_metagenome` + comparability matrix | ใช่ | ~1 สัปดาห์ | ตอบ I1 ว่างานนี้มีช่องว่างจริงไหม |

**เฟส 0 + 1+2 ให้ผลมากที่สุด และยังไม่ต้องใช้แหล่งข้อมูลใหม่**

สิ่งที่ควรแก้ก่อนเริ่ม เพราะกระทบ wall-clock มากกว่าตัว compute เอง:

- `22_esm_train.sh` **resume ไม่ได้** และมีเพดาน 8 ชม. ชนเมื่อไหร่เสียทั้ง 40 รอบ
- `10_shard.sh` ชน `MaxArraySize = 1001` เมื่อ test split โตเป็น ~750 assemblies
- `_dataset_facts.py` ยัง hardcode 116 assemblies / 16,944 fragments

> **หมายเหตุเรื่อง ORF:** ถ้าเปลี่ยนไปใช้ยีนจาก Prodigal ใน `08_label_qc` แทน six-frame
> translation ใน `esm2/orfs.py` จะลดกรดอะมิโนที่ผ่าน ESM-2 ลง ~3 เท่า (2.12 G → ~708 M)
> รวมกับ cap K=8 แล้ว GPU จะลดจาก ~6.3 ชม. เหลือระดับ 1 ชม. **ควรวัดบน subsample
> ~2,000 ชิ้นก่อนว่า MCC ไม่แย่ลง** แล้วค่อยเปลี่ยนทั้งชุด — และรายงานทั้งสองแบบ
> เพราะเป็นการตัดขาดจาก prototype เดิมที่โค้ดตั้งใจรักษาไว้

---

## 9. ภาคผนวก — วิธี reproduce ตัวเลขในไฟล์นี้

สคริปต์วิเคราะห์ที่ใช้เขียนไฟล์นี้เป็น ad-hoc ใน scratchpad (หายไปแล้ว) ตัวเลขทั้งหมด
reproduce ได้จากไฟล์ที่ commit ไว้แล้วในโปรเจกต์:

| ตัวเลขใน §ไหน | อ่านจาก |
|---|---|
| §2.1 ความสะอาด | `analysis/results/dataset_quality.csv` |
| §2.2 หน่วยวัด | `esm2-attention/results_mixed/esm2_variants.csv`, `baseline/results_mixed/{composition_baselines,tool_baselines,zou_mixed}.csv` |
| §2.3 strain leakage | คำนวณจาก `dataset pipeline1/data/dataset_mixed/*.csv` คอลัมน์ `assembly_accession` × `split` |
| §2.4 GC | `analysis/results/dataset_gc_by_class.csv`, `analysis/results/gc_signal.json` |
| §2.5 taxonomy | `analysis/results/dataset_taxonomy.csv` |
| §2.6 ขนาดพลาสมิด | `analysis/results/dataset_replicon_structure.csv` + `dataset pipeline1/data/metadata/replicons.csv` |
| §2.7 effective n | `dataset pipeline1/data/dataset_mixed/test.csv` groupby `replicon_id` |
| §4.1 cap K | `dataset_mixed/*.csv` groupby `replicon_id` แล้ว clip จำนวน fragment |
| §4.2 กฎขนาด | `dataset pipeline1/data/metadata/replicons.csv` คอลัมน์ `length` + `replicon_type` |
| §4.2 แหล่ง label 99.4% | `replicons.csv` คอลัมน์ `classification_source` |
| §5.3 ข้อจำกัดเครื่อง | `probe.txt` §3, §5, §6 |

หมายเหตุ: `analysis/dataset_stats.py` และ `analysis/gc_signal.py` ผลิตไฟล์ใน
`analysis/results/` ส่วนการวิเคราะห์ที่เหลือ (§2.3, §2.7, §4.1, §4.2) ยังไม่มีสคริปต์ถาวร
— ถ้าจะทำเฟส 1 ควรเขียนรวมไว้ใน `server/09_build_dataset.sh` เป็น audit gates ตาม §4.6
