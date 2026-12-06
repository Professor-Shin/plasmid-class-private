# สร้างชุดข้อมูล v2 บน CU-AIM — คู่มือรัน

> **สถานะ: เขียนแล้ว ยังไม่เคยรันบนเซิร์ฟเวอร์** · อ่าน §0 ก่อนเสมอ
>
> ขอบเขต (ตกลง 2026-12-06): **RefSeq อย่างเดียว ไม่เอาแหล่งอื่น** · ขยาย 500 →
> ไม่เกิน ~5,000 · รับวิธีเตรียมข้อมูลจาก geNomad เฉพาะ 2 ข้อ (core-gene label
> check, RC grouping) · เหตุผลทั้งหมดอยู่ใน [PLAN-dataset-v2.md](../PLAN-dataset-v2.md)
> และ [PLAN-scaling-ladder.md](../PLAN-scaling-ladder.md)

---

## 0. ก่อนรัน — 3 อย่างที่ยังไม่พร้อม

### 0.1 ⛔ HMM ของ GTDB ยังไม่มี (บล็อก `08`)

`08_label_qc.sh` ต้องการไฟล์ `$GTDB_MARKERS/gtdb_markers.hmm` ซึ่งคือชุด
single-copy core gene ของ GTDB (bac120 + ar122) รวมเป็นไฟล์เดียว

**ผมยังไม่ได้ยืนยัน URL ที่โหลดได้จริง** ทางเลือกที่ควรตรวจก่อน:

| ทาง | ข้อดี | ข้อเสีย |
|---|---|---|
| GTDB-Tk reference data | เป็นชุดเดียวกับที่ geNomad ใช้ | ใหญ่มาก (หลายสิบ GB) ทั้งที่เราใช้แค่ HMM |
| CheckM marker sets | เล็กกว่า ติดตั้งง่าย | คนละชุดกับ bac120 เป๊ะ ต้องบันทึกว่าใช้อะไร |
| ดึง Pfam/TIGRFAM ตาม accession ของ bac120 | เล็กที่สุด ตรงที่สุด | ต้องหา accession list มาก่อน |

**ถ้ายังไม่มี ให้ข้าม `08` ไปก่อน** — pipeline ที่เหลือทำงานได้ครบ แค่ไม่มีการ
ตรวจ chromid ด้วยยีน ซึ่งเป็น 1 ใน 2 ข้อที่รับมาจาก geNomad

### 0.2 ⛔ `prodigal` / `hmmsearch` ยังไม่อยู่ใน env

`00_setup_envs.sh` ไม่ได้ลงสองตัวนี้ ต้องเพิ่ม:

```bash
source server/env.sh
conda install -p "$ENV_ML" -c conda-forge -c bioconda prodigal hmmer
```

### 0.3 ⚠️ `stratify_by` ยังไม่ได้ทำ

แผนระบุให้ split แบ่งแบบ stratified ตาม genus เพื่อแก้ TVD 0.639 — **ยังไม่ได้
implement ใน step06** ตอนนี้มีแค่ `keep_assembly_together: true`

ผลคือ gate `genus TVD < 0.15` **น่าจะไม่ผ่าน**ในรอบแรก ให้รัน `09` ด้วย
`AUDIT_WARN_ONLY=1` แล้วอ่านรายงาน ถ้า TVD ยังสูงค่อยกลับมาทำ stratified filler
ใน `step06_split.py`

---

## 1. ลำดับการรัน

```bash
ssh cuaim && cd "$PROJECT" && source server/env.sh
```

| # | คำสั่ง | ที่ไหน | เวลา |
|---|---|---|---|
| 03 | `bash server/03_fetch_sources.sh` | login | ~15 นาที |
| 04 | `nohup bash server/04_fetch_reports.sh > server/logs/fetch-reports.txt 2>&1 &` | login | 1–2 ชม. |
| 05 | `sbatch server/05_ingest.sh` | sbatch | ~20 นาที |
| 06 | `SIMULATE=1 bash server/06_select.sh` แล้วค่อย `TARGET_ASSEMBLIES=1000 sbatch server/06_select.sh` | sbatch | ~5 นาที |
| 07 | `nohup bash server/07_fetch_fasta.sh > server/logs/fetch-fasta.txt 2>&1 &` | login | ~1 ชม. ที่ N=1000 |
| 08 | `sbatch --array=1-8%5 server/08_label_qc.sh` แล้ว `MERGE=1 sbatch server/08_label_qc.sh` | sbatch | 3–6 ชม. |
| 09 | `AUDIT_WARN_ONLY=1 sbatch server/09_cluster_build.sh` | sbatch | 3–5 ชม. |

```
[login]  03_fetch_sources ── 04_fetch_reports ─┐
[sbatch]                                       └─ 05_ingest ── 06_select ─┐
[login]                                              07_fetch_fasta ──────┘
[sbatch]                       08_label_qc ── 09_cluster_build ── gates
```

### จุดที่ต้องหยุดดูก่อนไปต่อ

**หลัง 05** — inventory บอกจำนวน replicon ทั้งคลัง ถ้าตัวเลขไม่ใกล้ 153,241
แปลว่า report โหลดไม่ครบ ให้รัน `04` ซ้ำ (มันข้ามไฟล์ที่มีแล้ว)

**หลัง `SIMULATE=1`** — นี่คือจุดคุ้มที่สุดของทั้ง pipeline ตารางที่พิมพ์ออกมา
บอกว่าแต่ละ N จะได้องค์ประกอบแบบไหน **ก่อนโหลดจีโนมสักตัว** เลือก N ตรงนี้

**หลัง 08 MERGE** — มันพิมพ์ผลกับเคสที่รู้คำตอบอยู่แล้ว (*Burkholderia* chr3
ควรถูกจับ, *Candidatus* Portiera ต้องไม่ถูกตัด) ถ้าผลไม่ตรง **อย่าไปต่อ** —
แปลว่าชุด HMM หรือ threshold ผิด

**หลัง 09** — อ่านรายงาน gate ทุกบรรทัด

---

## 2. ตรวจ gate กับชุดปัจจุบันได้เลย

```bash
python server/_audit_gates.py --warn-only
```

รันกับชุด 500 ตอนนี้จะได้ **7 จาก 9 gate ไม่ผ่าน** ซึ่งคือข้อบกพร่องทั้งหมดที่
หาเจอด้วยมือ — ใช้เป็น baseline ว่าชุดใหม่ต้องดีขึ้นแค่ไหน

---

## 3. ไฟล์ที่เพิ่มเข้ามา

| ไฟล์ | หน้าที่ | ทดสอบแล้ว? |
|---|---|---|
| `03`–`09_*.sh` | orchestration บน Slurm | ✅ syntax · ❌ ยังไม่รันจริง |
| `_assembly_reports.py` | โหลด + แปลง assembly report | ✅ parser ทดสอบกับไฟล์จริงจาก NCBI แล้ว |
| `_select_assemblies.py` | เลือก assembly + โหมด `--simulate` | ✅ ทดสอบกับ pool 66,230 จริง |
| `_audit_gates.py` | 9 gate | ✅ ทดสอบกับชุด 500 จริง (7 ไม่ผ่าน ตามคาด) |
| `_core_gene_qc.py` | Prodigal + hmmsearch core gene | ❌ **ยังไม่เคยรัน** ต้องมี HMM ก่อน |
| `../dataset pipeline1/config_v2.yaml` | config ของ v2 | ✅ โหลดได้ ค่าถูก |
| `step07_fragments.py` (`max_per_replicon`) | fragment cap | ⚠️ แก้แล้ว ยังไม่ได้รันทั้ง pipeline |

**สิ่งที่ไม่ได้แก้เลย:** `11`–`18`, `20`–`22`, `30` — อ่าน `DATASET_DIR` เหมือนเดิม
ถ้าจะให้ชี้ไปชุด v2 ให้ตั้ง `DATASET_DIR="$PROJECT/dataset pipeline1/data/dataset_v2"`

---

## 4. ที่ยังต้องทำต่อ

1. หา HMM ของ GTDB (§0.1) — บล็อก `08`
2. ลง `prodigal` + `hmmer` (§0.2)
3. `stratify_by` ใน `step06_split.py` (§0.3) — ถ้า gate TVD ไม่ผ่าน
4. `10_shard.sh` ชน `MaxArraySize = 1001` เมื่อ test split โตเกิน ~1,000 assembly
5. `_dataset_facts.py` ยัง hardcode 116 assemblies / 16,944 fragments
6. `22_esm_train.sh` resume ไม่ได้ + เพดาน 8 ชม. → ชนแล้วเสียทั้ง 40 รอบ
