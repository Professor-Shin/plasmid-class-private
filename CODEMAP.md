# CODEMAP

คู่มือโค้ดทีละไฟล์ กติกาและรูปแบบอยู่ใน `CLAUDE.md` หัวข้อ "CODEMAP — คู่มือโค้ดทีละไฟล์"
ต้องอัปเดตในรอบเดียวกับที่แก้โค้ด ส่วนประวัติการตัดสินใจอยู่ที่ `WORKLOG.md`

สร้างครั้งแรก 2026-12-19 จากการอ่านโค้ดทุกไฟล์ (124 ไฟล์ · 14,769 บรรทัด)
ไฟล์ที่ยังไม่ครอบคลุม: `slide/_deck_src/*`, `old resource/*`,
`dataset pipeline1/{verify_dataset,analyze_population,make_genus_matched}.py`,
`server/01b_rebuild_fasta_from_ncbi.py`

---

## กับดักที่ใช้กับทั้งโปรเจกต์

อ่านสี่ข้อนี้ก่อน เพราะมันอธิบายความผิดพลาดที่เกิดซ้ำได้มากที่สุด

**1. ไฟล์ใน `metadata_dir` ครึ่งหนึ่งไม่มี suffix เวอร์ชัน** `config.yaml` (v1) และ
`config_v2.yaml` ชี้ `data/metadata` เหมือนกัน ไฟล์ที่มี suffix จาก `report_tag`
อยู่ร่วมกันได้ (`clusters_v2.csv`, `fragments_v2.csv`, `replicons_split_v2.csv`,
`cluster_assignments_v2.csv`) ส่วนที่ **ไม่มี** จะถูกรอบล่าสุดทับเสมอ:
`assemblies.csv` · `assemblies_filtered_all.csv` · `download_status.csv` ·
`replicons.csv` · `sketch_cache_k21_s2000.npz`

**v3 ไม่โดนข้อนี้แล้ว** `config_v3.yaml` ตั้ง `metadata_dir: data/metadata_v3`
และ `06/07` เลิกฮาร์ดโค้ด `data/metadata` หันไปเรียก `resolve_meta_dir` แทน
แต่ `01 04 05 08 08b 09 23` **ยังฮาร์ดโค้ดอยู่** ต้องแก้ก่อนรันขั้นเหล่านั้นกับ v3

**2. sketch cache ไม่ตรวจว่า id ตรงกับ sequence** `step05_cluster.py` หาใน cache
ด้วย `replicon_id` อย่างเดียว ไม่เทียบ sha256 และ `replicon_id` คือ
`<accession>_<chr|p|unk><ลำดับภายในชนิดนั้น>` ถ้าป้ายของ replicon ตัวใดเปลี่ยน
ลำดับของตัวอื่นใน assembly เดียวกันเลื่อน แล้ว cache จะคืน sketch ของ sequence อื่น
**เงียบ ๆ** วิธีกัน: แยก `metadata_dir` ต่อเวอร์ชัน

**3. สี่ path ของฝั่งโมเดลต้องขยับพร้อมกัน** `dataset_dir` `cache_dir` `results_dir`
`baseline_dir` ชื่อไฟล์ cache สร้างจาก split + shard เท่านั้น ไม่มี identity ของ
dataset ขยับ `dataset_dir` แต่ลืม `cache_dir` = ใช้ embedding ของเวอร์ชันเก่า
โดยไม่มี error

**4. baseline รับ `--config` ครบแล้ว** (2026-12-23) ทั้งแปดตัวที่อ่าน config
รับ `--config` และมี `baseline/config_v3.yaml` แล้ว เหลือ `verify_features.py`
ที่ไม่รับ เพราะมันไม่อ่าน config เลย — ทดสอบ k-mer counter กับลำดับสังเคราะห์
อย่างเดียว **ยังต้องส่ง `--config config_v3.yaml` เองทุกครั้ง** default ยังเป็น v1
และไม่มีสคริปต์ใน `server/` ตัวไหนส่งให้

---

# `dataset pipeline1/` — ไปป์ไลน์สร้างชุดข้อมูล

### `config.yaml` · `config_v2.yaml` · `config_v3.yaml`
**ทำอะไร** พารามิเตอร์ทุกตัวที่เปลี่ยนชุดข้อมูล หนึ่งไฟล์ต่อหนึ่งเวอร์ชัน
**ทำงานยังไง** `utils.load_config` ทำ `yaml.safe_load` เฉย ๆ **ไม่มี schema ไม่มีการ
ตรวจคีย์แปลกปลอม** คีย์ที่พิมพ์ผิดจึงเงียบ · `path_for(cfg, key)` แปลง `paths.<key>`
เป็น path เต็มแล้ว `mkdir -p` ให้ · `report_tag` เป็น suffix ของไฟล์ผลลัพธ์ ·
`output_dir_key` ชี้ว่า `paths.<key>` ไหนคือโฟลเดอร์ของชุดนี้
**ต่างกันตรงไหน**

| | v1 `config.yaml` | v2 `config_v2.yaml` | v3 `config_v3.yaml` |
|---|---|---|---|
| `metadata_dir` | `data/metadata` | `data/metadata` | `data/metadata_v3` |
| `output_dir_key` | `dataset_mixed_dir` | `dataset_v2_dir` | `dataset_v3_dir` |
| `report_tag` | `_mixed` | `_v2` | `_v3` |
| `selection:` | ไม่มี | ไม่มี | มี |

**ต้องระวัง** v1 กับ v2 ใช้ `metadata_dir` **ร่วมกัน** ไฟล์ที่ไม่มี suffix จึงทับกัน
(ดูกับดักข้อ 1) v3 แยกแล้ว · `fasta_dir` ยังใช้ร่วมทุกเวอร์ชัน **โดยตั้งใจ** ·
`reports_dir: reports` ก็ใช้ร่วมเช่นกัน ไฟล์อย่าง `download_failures.csv` และ
`unknown_replicons.csv` **ไม่มี suffix** จึงถูกรอบล่าสุดทับ (ยังไม่ได้แก้) ·
บล็อก `selection:` อ่านโดย `06_select.sh` เท่านั้น ไม่ใช่ `run_pipeline.py` ·
เพิ่มคีย์ใหม่ใน config ไม่พอ ต้องมีโค้ดอ่านมันด้วย
**แก้ล่าสุด** `3a4e1fa` 2026-12-20 — สร้าง `config_v3.yaml`

### `run_pipeline.py`
**ทำอะไร** เรียก step01–07 ตามลำดับด้วย config เดียว
**ทำงานยังไง** `main()` อ่าน `--config` เลือก step จาก `--steps`/`--from` แล้วเรียก
ทีละตัว ไม่ส่งข้อมูลระหว่าง step — แต่ละ step อ่านไฟล์ที่ step ก่อนหน้าเขียนไว้ใน
`metadata_dir` log ลง `logs/pipeline.log`
**ต้องระวัง** ไม่ใส่ `--config` จะใช้ `config.yaml` (v1) **เงียบ ๆ** · `--steps` ถูก
`sorted(set())` สั่งสลับลำดับไม่ได้ · docstring อ้างว่าทุก step idempotent แต่จริง ๆ
มีแค่ step02 (FASTA ที่ md5 ผ่าน) กับ step05 (sketch cache) ที่ข้ามงานเดิม
**แก้ล่าสุด** `85acb60` 2026-09-24 — commit แรกของโปรเจกต์

### `pipeline/utils.py`
**ทำอะไร** ตัวช่วยร่วม: โหลด config, logger, บัญชีจำนวนที่หายต่อ stage, manifest, อ่าน FASTA
**ทำงานยังไง** `load_config` ตั้ง `PROJECT_ROOT` เป็นโฟลเดอร์ `dataset pipeline1/`
ทุก path ใน config resolve เทียบโฟลเดอร์นี้ · `path_for` **สร้างโฟลเดอร์ให้ทันที**
ทุกครั้งที่เรียก · `min_fragment_length` คืน `length_sampling.min` (1000) เมื่อ mode
เป็น `random_length` ไม่งั้นคืน `fragments.length` · `report_tag` ให้ suffix
**ต้องระวัง** `get_logger` เป็น logger ระดับ process ไม่ใช่ต่อ config · `min_fragment_length`
คือเหตุผลที่ step05/06 ใช้ 1000 แทน 5000 แต่ **step04 ไม่เรียกฟังก์ชันนี้** ·
`update_manifest` เก็บ `source` กับ `random_seed` ของรอบแรกที่เขียนไฟล์ ไม่อัปเดต
**แก้ล่าสุด** `88e207e` 2026-10-14 — รองรับ fragment ความยาวผสม และ feature GC/ori

### `pipeline/step01_filter_assemblies.py`
**ทำอะไร** อ่าน `assembly_summary.txt` กรองตามเกณฑ์ใน config แล้วเลือก assembly ที่จะโหลด
**ทำงานยังไง** `find_header_line` หาแถว header เอง (ห้ามใช้ `comment="#"`) ·
`run` กรองตามลำดับ assembly_level → version_status → group → GCF_ → ftp_path →
excluded_from_refseq · เขียนพูลเต็มที่ `assemblies_filtered_all.csv` แล้วเขียน
ที่เลือกแล้วที่ `assemblies.csv`
**ต้องระวัง** `config_v2.yaml` ตั้ง `sampling.enabled: false` ผลคือ `assemblies.csv`
= พูลเต็ม ไม่ใช่ตัวอย่าง v2 ตั้งใจให้ `server/06_select.sh` เขียนทับไฟล์นี้แทน
**อย่ารัน step01 ด้วย config v2 แล้วต่อ step02 ตรง ๆ** · ถ้า `data/raw/assembly_summary.txt`
มีอยู่แล้วจะใช้เลย ไม่ตรวจว่าตรงกับ `source.url`
**แก้ล่าสุด** `85acb60` 2026-09-24 — commit แรก

### `pipeline/step02_download_fasta.py`
**ทำอะไร** โหลด `*_genomic.fna.gz` และ `*_assembly_report.txt` ของทุกแถวใน `assemblies.csv`
**ทำงานยังไง** `ThreadPoolExecutor` ตาม `download.workers` · โหลด `md5checksums.txt`
ก่อน ถ้ามี `.fna.gz` แล้วตรวจ md5 ผ่านก็ข้าม · `fetch` เขียน `.part` แล้ว `replace`
กันไฟล์ขาด · เขียน `download_status.csv` และ `reports/download_failures.csv`
**ต้องระวัง** การ "ข้าม" ยังต้องอ่านไฟล์ทั้งไฟล์เพื่อคำนวณ md5 ทุกรอบ — พูลใหญ่จะช้า ·
md5 ไม่ตรงถูก `unlink` แล้วโหลดใหม่เงียบ ๆ · โหลด assembly report ไม่ได้ **ไม่ถือว่า fail**
step03 จะตกไปใช้ defline · `fasta_dir` ใช้ร่วมทุกเวอร์ชันและไม่เคยลบของเก่า
**แก้ล่าสุด** `85acb60` 2026-09-24 — commit แรก

### `pipeline/step03_parse_replicons.py`
**ทำอะไร** แตก FASTA เป็น replicon รายเรคคอร์ด ติดป้าย chromosome / plasmid / unknown
**ทำงานยังไง** `run()` สร้าง task หนึ่งตัวต่อหนึ่ง assembly (acc + path + 5 ฟิลด์ meta)
แล้วส่งเข้า `mp.Pool` ด้วย `imap_unordered` · งานจริงอยู่ใน `parse_assembly()` ซึ่งใช้
assembly report ก่อน (`Assigned-Molecule-Location/Type` + role ต้องเป็น
`assembled-molecule`) แล้วค่อย defline ลำดับนี้มาจาก `replicons.classification_sources` ·
`sequence_stats()` คำนวณ `gc_content` `non_acgt` ด้วย `str.count` · เขียน
`metadata/replicons.csv` หลัง sort ด้วย `(assembly_accession, record_order)`
**ต้องระวัง** `replicon_id = <acc>_<chr|p|unk><ลำดับภายในชนิด>` — ป้ายเปลี่ยน ID เลื่อน
และ sketch cache ของ step05 ใช้ ID นี้เป็น key (ดูกับดักข้อ 2) · `chromid` ใน defline
และ `linkage group` ใน report นับเป็น chromosome · `08_label_qc.sh` โหมด MERGE
**เขียนทับ** `replicons.csv` หลัง step03 (สำรองไว้ที่ `replicons.pre_qc.csv`)
รัน step03 ใหม่จะทับผล QC นั้น · จำนวน worker มาจาก `STEP03_WORKERS` →
`SLURM_CPUS_PER_TASK` → `replicons.workers` → `min(คอร์ว่าง, 8)` ตามลำดับ แปลว่า
**submit PREP ด้วยกี่คอร์ก็ได้ worker เท่านั้นเอง** ไม่ต้องแก้โค้ด และ default ถูก cap
ไว้ที่ 8 เพื่อไม่ให้รันบน login node แล้วกินทั้งโหนด · ใช้ `fork` ไม่ใช่ `spawn` เพราะ
worker ต้องการ regex ระดับโมดูลกับค่าที่ `_init_worker` ตั้งไว้ · ผลลัพธ์ไม่ขึ้นกับว่า
worker ไหนเสร็จก่อน เพราะ sort ตอนท้ายด้วยคีย์ที่ไม่ซ้ำ
**แก้ล่าสุด** `e0475e0` 2026-12-20 — ขนานด้วย multiprocessing และเปลี่ยน
`Counter(seq.upper())` เป็น `str.count` (เดิมกิน 76% ของเวลาทั้ง step) ผลลัพธ์
byte-identical กับของเดิมที่วัดแล้ว

### `pipeline/step04_qc.py`
**ทำอะไร** วัดคุณภาพ replicon และ assembly เป็นตาราง ไม่ทิ้งแถวไหนเลย
**ทำงานยังไง** อ่าน `assemblies.csv` `download_status.csv` `replicons.csv` แล้วนับ
ชนิด replicon, assembly ที่มีทั้งสองชนิด, sha256 ซ้ำ, non-ACGT, replicon สั้น,
สถิติความยาว · เขียน `reports/data_qc.{csv,txt}`, `qc_per_assembly.csv`,
`qc_duplicate_sequences.csv`
**ต้องระวัง** **ใช้ `fragments.length` (5000) เสมอ แม้ mode เป็น `random_length`**
ซึ่ง step05/06 ใช้ 1000 ตัวเลข `replicons_shorter_than_fragment_length` กับ
`expected_fragments` ในรายงานนี้จึงเป็นของ 5 kb ไม่ใช่ชุดที่สร้างจริง · ผลไม่มี suffix
**แก้ล่าสุด** `85acb60` 2026-09-24 — commit แรก

### `pipeline/step05_cluster.py`
**ทำอะไร** จัดกลุ่ม replicon ที่ซ้ำหรือคล้ายกันด้วย MinHash (Mash ANI) + containment
เพื่อใช้เป็นหน่วยแบ่ง split — **ไม่ตัดแถวทิ้ง**
**ทำงานยังไง** เลือก chromosome/plasmid ที่ยาว ≥ `min_fragment_length(cfg)` ·
รวม sha256 ซ้ำด้วย union-find · sketch แบบ bottom-k บน canonical k-mer ·
สร้างคู่ผู้สมัครจาก inverted index (ตัด hash ที่อยู่ใน >500 replicon) ·
เชื่อมเมื่อ `ani ≥ 0.95 และ length_ratio ≥ 0.90` หรือ `containment ≥ 0.90 และ sample ≥ 50`
**ต้องระวัง** sketch cache อ่านทั้งไฟล์ `.npz` เดิมและโฟลเดอร์ chunk ที่
`_sketch_prepass.py` เขียน · sketch ใหม่เขียนลง chunk เท่านั้น ไฟล์ `.npz` ใหญ่
เป็น read-only · replicon ที่ถูกตัดออก (unknown หรือสั้นกว่า min) ได้ `cluster_id = ""`
**ไม่ใช่ singleton** ตามที่คอมเมนต์บอก และ step06 กรองทิ้ง · `compare_across_replicon_types: true`
ทำให้ chromosome–plasmid ที่คล้ายกันรวมเป็นคลัสเตอร์เดียวได้
**แก้ล่าสุด** `4152576` 2026-12-13 — อ่าน chunk ที่ `08b_sketch.sh` ทำไว้ล่วงหน้า
และเขียน sketch ใหม่เป็น chunk แทนการเขียนไฟล์เดียวตอนจบ กันงาน 9 ชม. หายเมื่อโดน
time limit ตัด

### `pipeline/step06_split.py`
**ทำอะไร** แบ่ง train/validation/test ระดับ split group ด้วย greedy quota fill รายสกุล
**ทำงานยังไง** ถ้า `dedup_plasmids: true` อ่าน `reports/similarity_pairs<tag>.csv`
แล้ว**ทิ้งพลาสมิดที่ linked กับตัวที่เก็บไปแล้ว** ไล่จากตัวยาวที่สุด (กฎของ CD-HIT
ไม่ใช่ลบทั้ง component) · พลาสมิดที่เหลือได้ `split_group_id = replicon_id` ของตัวเอง
ไม่ใช่ `cluster_id` เพราะไม่มีคู่ที่ linked เหลือให้ต้องมัดรวมแล้ว · ถ้า `keep_assembly_together: true` รวม cluster ที่แชร์ assembly เป็น
`split_group_id` เดียว · แบ่ง bucket เป็น chromosome-only / plasmid-only / mixed
· **ถ้า `stratify_by` ถูกตั้ง จะเทโควตารอบเดียวรายสกุลทั้งคลัง ไม่แยก bucket**
(relative deficit ของสกุลนั้นก่อน tie-break ด้วย deficit ของทั้งคลัง — กฎเดียวกับทางเดิม ต่างแค่ไม่แบ่ง bucket) · ถ้าไม่ตั้ง
ใช้ทางเดิมคือเทแยกต่อ bucket ด้วย relative deficit — v1/v2 เดินทางนั้น · ตรวจ leak แล้ว raise ถ้า cluster
อยู่มากกว่าหนึ่ง split
**ต้องระวัง** `cluster_weight` ตอน `balance_by: fragment_count` **clip ด้วย
`fragments.max_per_replicon` แล้ว** ไม่ใช่ `length // min_fragment_length` ล้วน
(ของเดิมทำให้โครโมโซม 5 Mb นับเป็น 5,000 ทั้งที่ปล่อยจริง 8) ·
`dedup_plasmids: true` ใน `config_v3.yaml` **ลดพลาสมิดจาก 35,531
เหลือ 20,149** — ตัวเลขพลาสมิดในรายงานหลังขั้นนี้จึงไม่ตรงกับ `replicons.csv` ·
**ขั้นนี้พึ่ง output ของ step05 ที่อยู่ใน `reports/` ไม่ใช่ `metadata_dir`** ถ้าไฟล์
ไม่มีจะ raise · โครโมโซมไม่ถูก dedup และยังมัดรวมตาม cluster เหมือนเดิม ·
`weight = length // min_fragment_length` ไม่รู้จัก `max_per_replicon`
genus TVD ในรายงานของขั้นนี้ยังเป็น **ค่าประมาณ** gate จริงต้องดูผลจาก
`_audit_gates.py` ซึ่งวัดบนจำนวน fragment จริง ·
genus คือคำแรกของ `organism_name` ไม่ใช่ taxonomy จริง · log ที่บอกว่า assembly ข้าม
split เป็นเรื่อง "expected" ล้าสมัยสำหรับ v2 ที่ตั้งใจให้เป็น 0
**แก้ล่าสุด** `7ecd570` 2026-12-24 — merge ด้วย split_group_id และนับ fragment จริงแทนการประมาณ
ให้ไปกองที่ split เดียว

### `pipeline/step07_fragments.py`
**ทำอะไร** ตัด replicon ที่แบ่ง split แล้วเป็น fragment ลง FASTA และ CSV ของแต่ละ split
**ทำงานยังไง** จัดกลุ่มตามไฟล์ FASTA เพื่ออ่านไฟล์ละครั้ง · mode `random_length`
สุ่มความยาว log-uniform 1,000–100,000 ด้วย RNG ที่ผูกกับ `replicon_id` ส่วนท้ายที่
สั้นกว่า min ถูกรวมเข้าหน้าต่างก่อนหน้า · `max_per_replicon` > 0 แล้วสุ่มเลือกเก็บ
`cap` หน้าต่าง · ทิ้ง fragment ที่ non-ACGT เกินเกณฑ์
**ต้องระวัง** `dataset_dir` มาจาก `fragments.output_dir_key` ถ้า config ไม่ระบุจะตกไป
`data/dataset` (ชุด 5 kb เดิม) **แล้วเขียนทับ** · FASTA เปิดแบบ `"w"` ตั้งแต่ต้น
รันพังกลางทางเหลือไฟล์ถูกตัด · `fragment_id` เป็นเลขลำดับ จึงไม่คงที่ข้ามเวอร์ชัน ·
cap ถูกใช้ **ก่อน** กรอง non-ACGT replicon จึงอาจได้น้อยกว่า cap
**แก้ล่าสุด** `0ca2c69` 2026-12-07 — สร้างชุด v2 บนเซิร์ฟเวอร์

---

# `server/` — สคริปต์ Slurm

ลำดับการรันของสาย v2/v3: `00` → `_fetch_gtdb_markers.sh` → `03` → `04` → `05` →
`06` → `07` → `08 PREP` → `08 array` → `08 MERGE` → `08b` → `09`
สาย baseline/โมเดล (ยังเป็น v1 ทั้งหมด): `10` → `11/12/16/17` → `13` → `14` · `18` · `20` → `21` → `22` · `30`

### `server/env.sh`
**ทำอะไร** กำหนดค่าเฉพาะ CU-AIM ทั้งหมดให้สคริปต์อื่น `source`
**ทำงานยังไง** `source env.local.sh` ก่อน แล้วตั้ง default แบบ `: "${VAR:=...}"`
ค่าที่ตั้งไว้แล้วชนะ · ฝั่ง CPU `QOS_CPU=cpu40h` `CPUS_PER_TOOL=${SLURM_CPUS_PER_TASK:-4}`
`MAX_PARALLEL=10` ·
ฝั่ง GPU `QOS_GPU=gpu40g` `GRES_GPU=gpu:7g.40gb:1` `TIME_EMBED/TIME_TRAIN=08:00:00` ·
ชุด v2 `DATASET_CONFIG=config_v2.yaml` `TARGET_ASSEMBLIES=1000` `MAX_PER_SPECIES=2`
`CORE_GENE_MIN=2` `CHROMID_POLICY=separate` `N_SHARDS=8` `FRAG_CAP=8`
**Slurm** ไม่ใช่ sbatch
**ต้องระวัง** `PROJECT` default เป็น placeholder ต้องตั้งใน `env.local.sh` (gitignored)
มีแต่ `00` ที่เช็ก · `REPO` `SERVER_LOGS` `SNAPSHOT_DIR` เป็น `export X=...`
**ตรง ๆ ไม่ใช่ `:=`** ตั้งทับจากข้างนอกไม่ได้ · ส่วน `DATASET_DIR` `SHARD_DIR` `TOOL_OUT`
เปลี่ยนเป็น `:=` แล้วตั้งแต่ 2026-12-25 และ**ชี้ v3** (`dataset_v3` `shards_v3` `out_v3`)
ของ v1 อยู่ที่ `DATASET_V1_DIR` · `TOOLS_CONFIG` / `BASELINE_CONFIG` default เป็น
`config_v3.yaml` ของแต่ละฝั่ง ทุกสคริปต์ต้องส่งต่อด้วย `--config` ·
`CPUS_PER_TOOL` **ตามการจัดสรรของ Slurm เองถ้ามี** ไม่งั้น 4 (ลดจาก 8 เมื่อ 2026-12-27
เพราะ probe v3 วัด `cpu_seconds/wall_seconds` ได้ 1.69–4.70 ทั้งสี่ tool ไม่มีตัวไหน
ใช้เกิน 5 CPU) · `MAX_PARALLEL=10` คือ 10 × 4 = เพดาน 40 CPU ของ cpu40h ซึ่งเป็น
**เพดานต่อผู้ใช้** ไม่ใช่ต่อ job — ถ้ายิงหลาย array พร้อมกัน `%throttle` ของทุกตัว
**ต้องรวมกัน** ไม่เกินค่านี้ · `TARGET_ASSEMBLIES` default 1000
ชุดใหญ่ต้องตั้งเอง — **แต่ตั้งแต่ v3 ค่านี้กับ `MAX_PER_SPECIES` ไม่มีผลแล้วถ้า config
มีบล็อก `selection:`** `06_select.sh` จะใช้ค่าจาก config แทน · `META_DIR` **default
เป็นค่าว่างโดยตั้งใจ** `resolve_meta_dir` เติมให้จาก config ตั้งเองได้แต่ต้องตรงกัน · `SHARDS_PER_TASK`
default 1 = พฤติกรรมเดิม (array task ละ shard) `HMM_CPUS` default 1 เพราะ hmmsearch
วัดแล้วใช้ได้ไม่เกิน 1.11 คอร์ เพิ่มแล้วจ่ายเปล่า
ไม่งั้นสคริปต์หยุด · `POOL_DIR` ชี้ `data/metadata` เสมอ เป็นพูลร่วมทุกเวอร์ชัน
ไม่ใช่ output ของเวอร์ชันไหน · `DATASET_OUT_DIR` **ว่างโดยตั้งใจเหมือน `META_DIR`**
`resolve_dataset_dir` เติมให้จาก config · `DATASET_V2_DIR` ยังอยู่แต่ไม่มีใครใช้แล้ว
หลัง 09 เลิกส่งให้ audit
**แก้ล่าสุด** `ab6924d` 2026-12-25 — ชี้ `DATASET_DIR`/`SHARD_DIR`/`TOOL_OUT` ไป v3
และเพิ่ม `TOOLS_CONFIG` `BASELINE_CONFIG` `DATASET_V1_DIR` · ก่อนหน้า `b9f2228` 2026-12-20
เพิ่ม `SHARDS_PER_TASK` กับ `HMM_CPUS` ให้ 08
ขนานข้างในจ็อบได้ · ก่อนหน้า `d8141d7` เพิ่ม `DATASET_OUT_DIR` (ว่าง) คู่กับ `META_DIR`
เพื่อให้ audit ของ 09 ตรวจชุดที่ build จริง

### `server/lib.sh`
**ทำอะไร** ฟังก์ชันช่วยที่ job script ทุกตัว source ต่อจาก env.sh
**ทำงานยังไง** `cuaim_modules [gpu]` ทำ `module purge` แล้วโหลด conda (+CUDA) ·
`cuaim_activate <prefix>` เปิด env ด้วย path เต็ม · `run_tool` เลือก conda/singularity ·
`timed_tool` ห่อด้วย `_timed_run.py` เก็บ wall/CPU/RSS · `shard_for_task` แปลง
เลขบรรทัดเป็นชื่อ shard ของ manifest · **`foreach_shard <manifest> <fn>`** เรียก `fn`
ทีละ shard ตลอด**ช่วง**ที่ array task นี้รับผิดชอบ · `resolve_meta_dir` อ่าน `paths.metadata_dir`
จาก `$DATASET_CONFIG` ด้วย pyyaml แล้วตั้ง/ตรวจ `$META_DIR` · `resolve_dataset_dir`
ทำแบบเดียวกันกับ `paths[fragments.output_dir_key]` แล้วตั้ง/ตรวจ `$DATASET_OUT_DIR` ·
`resolve_tools_dirs` อ่าน `shard_dir`/`out_dir`/`dataset_dir`/`results_dir` จาก
`$TOOLS_CONFIG` แล้ว **`return 1` ถ้า `SHARD_DIR`/`TOOL_OUT`/`DATASET_DIR` ของ shell
ไม่ตรง** — กันกรณีที่เครื่องมือไปเจอ shard ของชุดเก่าแล้วข้ามทุกตัวโดยไม่มี error
**Slurm** ไม่ใช่ sbatch
**ต้องระวัง** ทุก job ต้องเรียก `cuaim_modules` เอง batch job ไม่รับโมดูลจากเทอร์มินัล
ที่ submit · `shard_for_task` ล้มถ้าไม่มี `manifest.csv` (ต้องรัน 10 ก่อน) ·
**`foreach_shard` ต้องเป็นคำสั่งสุดท้ายของ job script ห้ามเรียกใน `if` หรือ `||`**
เพราะ bash ปิด `errexit` ตลอดการเรียกที่อยู่ในบริบทนั้น รวมถึงฟังก์ชันซ้อนและ subshell
ด้วย — ด้วยเหตุผลเดียวกัน shard ที่ล้มจะทำให้ทั้ง task ล้ม ไม่ใช่ข้ามไปตัวถัดไป
(resubmit ได้ เพราะทุกสคริปต์ข้าม shard ที่มีผลแล้ว ถ้า shard ไหนพังถาวรให้ข้ามด้วย
`SHARD_RANGE`) · ความกว้างของช่วงมาจาก `SHARDS_PER_TASK` ถ้าตั้ง ไม่งั้น
`ceil(shards / SLURM_ARRAY_TASK_MAX)` ไม่งั้น 1 ·
singularity รองรับแค่ platon กับ mob_recon · **`resolve_meta_dir` ต้องเรียกหลัง
`cuaim_activate`** เพราะใช้ pyyaml ของ env ไม่ใช่ `python3` เปล่าของ login node ·
มันตั้ง `META_DIR` จาก `paths.metadata_dir` ของ `$DATASET_CONFIG` และ **`return 1`
ถ้า `META_DIR` ที่ตั้งมาไม่ตรงกับ config** ไม่ได้แค่เตือน · `resolve_dataset_dir`
มีข้อจำกัดและพฤติกรรมเหมือนกันทุกข้อ และอ่านคีย์เดียวกับที่
`step07_fragments.py:153` ใช้เลือกโฟลเดอร์ปลายทาง จึงขยับตาม config เสมอ
**แก้ล่าสุด** `d8141d7` 2026-12-20 — เพิ่ม `resolve_dataset_dir` เพราะ 09 ส่ง
`$DATASET_V2_DIR` ให้ audit ตายตัว พอ config ขยับไป v3 audit จะไปตรวจชุดเก่าแล้วบอกว่าผ่าน

### `server/00_setup_envs.sh`
**ทำอะไร** ตั้งค่าครั้งเดียว: สร้าง conda env 5 ตัว โหลด DB ของ 4 เครื่องมือ และ cache น้ำหนัก ESM-2
**ทำงานยังไง** เลือก solver (mamba → libmamba → classic) · `create_env` ข้ามถ้ามี
`.setup_ok` ไม่งั้น `rm -rf` แล้วสร้างใหม่ · ลำดับ plasmid-ml → platon → mobsuite →
plasme → plasmidhunter แล้วโหลด DB (PLASMe 12.4 GB, curl resume, เช็ก md5)
**Slurm** ไม่ใช่ sbatch — ต้องรันใน `srun --pty`
**ต้องระวัง** รันบน login node ตรง ๆ โดน OOM kill (exit 137) · env ที่ไม่มี `.setup_ok`
**โดน `rm -rf` ทิ้ง** รวมถึง env ที่สร้างเองไว้ก่อน · **ไม่ลง `mcl`** ใน env plasme
ซึ่ง `23` ต้องใช้ ต้องลงเอง · ใช้ดิสก์ราว 36 GB
**แก้ล่าสุด** `885a3f5` 2026-11-02 — resume การโหลด PLASMe แทนที่จะยอมแพ้ที่ 3 GB

### `server/01_sync_from_laptop.sh`
**ทำอะไร** rsync ชุดข้อมูล v1 และผลเดิมจากแล็ปท็อปขึ้น CU-AIM พร้อมทำ manifest md5
**ทำงานยังไง** รันบน**แล็ปท็อป** ไม่ source env.sh ต้องตั้ง `CUAIM_USER` และ `PROJECT` ·
ส่ง 14 รายการ เขียน md5 ของ 8 รายการแรกลง `server/dataset_md5.txt`
**Slurm** ไม่ใช่ sbatch
**ต้องระวัง** ต้องต่อ VPN จุฬา ใช้ key + IP ตรง ไม่ผ่าน alias `cuaim` · **ของ v1 เท่านั้น** ·
ไม่ส่งโค้ด ต้อง `git pull` บนเซิร์ฟเวอร์เอง · **rsync ทับ** `baseline/results_mixed`
และ `esm2-attention/results_mixed` บนเซิร์ฟเวอร์
**แก้ล่าสุด** `1b198e8` 2026-10-19 — แก้ glibc/torch ไม่เข้ากัน

### `server/02_verify_data.sh`
**ทำอะไร** ตรวจว่าข้อมูลที่ sync มาเหมือนต้นฉบับก่อนใช้คอมพิวต์
**ทำงานยังไง** `md5sum -c server/dataset_md5.txt` แล้วรัน `verify_dataset.py` และ
`server/_dataset_facts.py`
**Slurm** cpu / cpu40h / 2 cpu / 8G / 01:00:00
**ต้องระวัง** ต้องรัน 01 ก่อน · **ตรวจ v1 เท่านั้น** `DATASET_DIR` ล็อกไว้ ใช้ยืนยัน v2 ไม่ได้
**แก้ล่าสุด** `8ed6630` 2026-10-26 — จัดเอกสารและสคริปต์ฝั่งเซิร์ฟเวอร์ให้ตรงกัน

### `server/03_fetch_sources.sh`
**ทำอะไร** แช่แข็ง `assembly_summary.txt` ของ RefSeq เป็น snapshot ลงวันที่ แล้วรัน step01
**ทำงานยังไง** โหลดจาก NCBI ไป `data/sources/$SOURCE_SNAPSHOT/` ข้ามถ้ามีแล้ว ·
เขียน `MANIFEST.txt` (sha256, bytes, rows, RefSeq release) · copy ไป
`data/raw/assembly_summary.txt` · `run_pipeline.py --steps 1`
**Slurm** ไม่ใช่ sbatch (login node เพราะต้องมีเน็ต)
**ต้องระวัง** `cp -f` **ทับ** `data/raw/assembly_summary.txt` · snapshot ที่มีแล้ว
ไม่ถูกโหลดใหม่ อยากได้ catalogue ใหม่ต้องตั้ง `SOURCE_SNAPSHOT` เป็นค่าใหม่ ·
NCBI เขียนทับ URL ทุกวัน snapshot เก่ากู้คืนจาก NCBI ไม่ได้
**แก้ล่าสุด** `f945958` 2026-12-10 — ให้ snapshot มีเลขเวอร์ชันที่คนอื่นอ้างอิงได้

### `server/04_fetch_reports.sh`
**ทำอะไร** โหลด assembly report ทุกไฟล์ในพูลที่กรองแล้ว (~66k ไฟล์ ~1 GB)
**ทำงานยังไง** `_assembly_reports.py fetch --pool assemblies_filtered_all.csv
--reports-dir $REPORTS_CACHE --workers ${DL_WORKERS:-8}`
**Slurm** ไม่ใช่ sbatch (login node, แนะนำ `nohup`, ~1–2 ชม.)
**ต้องระวัง** ต้องรัน 03 ก่อน · resume ได้ ไฟล์ที่โหลดแล้วถูกข้าม
**แก้ล่าสุด** `0ca2c69` 2026-12-07 — สร้างชุด v2 บนเซิร์ฟเวอร์

### `server/05_ingest.sh`
**ทำอะไร** แปลง report ที่โหลดมาเป็น `replicon_inventory.csv` ตารางเดียว
**ทำงานยังไง** `srun python _assembly_reports.py inventory --out data/metadata/replicon_inventory.csv`
**Slurm** cpu / cpu40h / 8 cpu / 32G / 02:00:00
**ต้องระวัง** ต้องรัน 04 ให้ครบก่อน · เขียนทับ `replicon_inventory.csv` ทุกครั้ง
**แก้ล่าสุด** `0ca2c69` 2026-12-07 — สร้างชุด v2 บนเซิร์ฟเวอร์

### `server/06_select.sh`
**ทำอะไร** เลือก assembly ตามเป้าหมายโดยใช้ inventory แล้วเขียน `assemblies.csv`
**ทำงานยังไง** `resolve_meta_dir` ได้ `$META_DIR` จาก config · อ่านบล็อก `selection:`
ของ config ด้วย python แล้ว `eval` เป็นตัวแปร `CFG_*` · ลำดับความสำคัญคือ
`*_OVERRIDE` → `CFG_*` (config) → env.sh · เรียก `_select_assemblies.py --meta-dir
$META_DIR --pool-dir $POOL_DIR --target-n --max-per-species --cap --seed`
[+ `--require-genus-both-classes` ถ้า config สั่ง] · `SIMULATE=1` พิมพ์บันได
อย่างเดียวโดยไม่เขียนไฟล์ (รันด้วย `bash` ไม่ผ่าน srun) และใช้ `--ladder $TARGET_N`
แทนบันได default ของ python ตั้ง `LADDER="500 1000 ..."` เพื่อใส่หลายค่าได้
**Slurm** cpu / cpu40h / 4 cpu / 16G / 00:30:00
**ต้องระวัง** **เขียนทับ** `assemblies.csv` ที่ 07 และ step02 อ่าน ไม่มีการสำรอง ·
รัน `SIMULATE=1` ก่อนเสมอ · **`TARGET_ASSEMBLIES` กับ `MAX_PER_SPECIES` ใน env.sh
ไม่มีผลถ้า config มีบล็อก `selection:`** (v3 มี · v1/v2 ไม่มี) ค่าที่ใช้จริงถูกพิมพ์
ออกมาพร้อมบอกว่ามาจากไหน · `TARGET_N_OVERRIDE`/`MPS_OVERRIDE` มีไว้ลองค่าตอน
simulate เท่านั้น ค่าที่ใช้สร้างชุดจริงต้องอยู่ใน config ไม่งั้นมันหายไปกับเทอร์มินัล ·
`--pool-dir` ชี้ `$POOL_DIR` = `data/metadata` เสมอ **ไม่ใช่** `$META_DIR` เพราะ
`assemblies_filtered_all.csv` กับ `replicon_inventory.csv` เป็นของร่วมทุกเวอร์ชัน
**แก้ล่าสุด** `3a4e1fa` 2026-12-20 — เลิกฮาร์ดโค้ด `data/metadata` · ย้ายพารามิเตอร์
การเลือกไปอยู่ใน config · ต่อ `--require-genus-both-classes` (§5.2)

### `server/07_fetch_fasta.sh`
**ทำอะไร** โหลด FASTA เฉพาะ assembly ที่ 06 เลือก (step02)
**ทำงานยังไง** `resolve_meta_dir` · ตรวจว่ามี `$META_DIR/assemblies.csv` ถ้าไม่มี
`exit 1` · นับแถว · `run_pipeline.py --config $DATASET_CONFIG --steps 2`
**Slurm** ไม่ใช่ sbatch — **login node** เพราะ compute node ไม่มีเน็ต งานจึงตายพร้อม
SSH ให้รันใน `tmux new -s v3` แล้ว `Ctrl-b d` (หรือ `nohup` ถ้าไม่ต้องการหน้าจอ)
**ต้องระวัง** ต้องรัน 06 แบบไม่ใช่ SIMULATE ก่อน ไม่งั้นโหลดตาม `assemblies.csv` เก่า ·
resume ได้ (step02 ข้ามไฟล์ที่ md5 ผ่าน) · `fasta_dir` **ใช้ร่วมทุกเวอร์ชันโดยตั้งใจ**
ตั้งชื่อตาม accession จึงไม่ทับกันและไม่โหลดซ้ำ
**แก้ล่าสุด** `3a4e1fa` 2026-12-20 — เลิกฮาร์ดโค้ด `data/metadata` ซึ่งทำให้บรรทัดนับ
จำนวนกับ step02 ชี้คนละโฟลเดอร์ได้

### `server/08_label_qc.sh`
**ทำอะไร** ตรวจป้าย replicon ด้วยกฎ core-gene (prodigal + hmmsearch กับ GTDB marker)
แล้วเปลี่ยนป้าย plasmid ที่มี core gene ≥ `CORE_GENE_MIN` เป็น chromid และกัน
assembly ที่แตกเป็นชิ้นออกเป็น `shattered`
**ทำงานยังไง** `resolve_meta_dir` ตั้ง `$META` จาก config · สามโหมดในสคริปต์เดียว
เช็กตามลำดับ `MERGE` → `PREP` → array task · array task หนึ่งตัวถือ shard ติดกัน
`SHARDS_PER_TASK` ตัว (`FIRST=(T-1)*SPT+1`) แล้วรันทั้งช่วงขนานกันเองด้วย
`xargs -P` เขียน log แยกเป็น `server/logs/label-qc-<arrayjobid>/shard-<n>.log` ·
`PREP=1` รัน step03 สร้าง `replicons.csv` · array task ทำ QC หนึ่ง shard ·
`MERGE=1` สำรอง `replicons.pre_qc.csv` (`cp -n`) แล้ว **เขียนทับ** `replicons.csv`:
ตั้ง `replicon_type = "shattered"` ก่อน (ไม่ขึ้นกับ policy) แล้วค่อยใช้
`CHROMID_POLICY` (default `separate`) กับที่เหลือ
**Slurm** cpu / cpu40h / **13 cpu / 16G / 24:00:00** / array ไม่มีใน header ต้องส่งเอง ·
PREP กับ MERGE เป็นงานเธรดเดียว ให้ override กลับเป็น `--cpus-per-task=1` ตอน sbatch
**ต้องระวัง** `cp -n` แปลว่า **สำรองแค่ครั้งแรก** รัน MERGE ซ้ำจะไม่ทับ
`replicons.pre_qc.csv` ซึ่งเป็นสิ่งที่ต้องการ แต่หมายความว่า MERGE รอบสองอ่าน
`replicons.csv` ที่ผ่าน QC มาแล้ว ถ้าอยากได้ผลที่ derive จากศูนย์ต้อง
`cp replicons.pre_qc.csv replicons.csv` ก่อน · ลำดับ 07 → PREP → array → MERGE
และต้องรอ array จบครบก่อน MERGE ·
`N_SHARDS` ต้องเท่ากับขนาด array — default ใน env.sh คือ 8 แต่ header แนะนำ 200
**สองค่านี้ไม่ตรงกัน** · **`N_SHARDS` ต้องเท่ากับ `SHARDS_PER_TASK` × ขนาด array**
ไม่งั้น shard ท้าย ๆ ไม่มีใครทำและ MERGE จะล้มตอนหา `.tbl` ไม่ครบ ·
**รัน PREP ซ้ำหลัง MERGE จะสร้าง `replicons.csv` ใหม่ทับผลที่เปลี่ยนป้ายแล้ว** ·
ต้องมี `gtdb_markers.hmm` ก่อน · `$META` มาจาก config แล้วไม่ฮาร์ดโค้ด
เปลี่ยน `DATASET_CONFIG` คือเปลี่ยนชุดที่ถูก QC และถูกเขียนทับ ·
**partition `cpu` รันได้ทีละ 3 job** (`limit_job_cpu` MaxJobsPU=3 MaxSubmitPU=30)
ขนาด array จึงเพิ่มความเร็วไม่ได้ ต้องขนานข้างในจ็อบ · `data/label_qc/` **ใช้ร่วม
ทุกเวอร์ชัน** `.tbl` ของ v2 ถูกนำมาใช้ซ้ำ (`run_assembly` ข้ามตัวที่มี `.tbl` แล้ว)
ซึ่งถูกต้องเพราะ key เป็น accession แต่แปลว่า MERGE เห็น `.tbl` ของ accession
ที่ไม่ได้อยู่ใน `replicons.csv` ของเวอร์ชันนี้ด้วย · รัน task เดิมซ้ำได้เลยเมื่อล้ม
**แก้ล่าสุด** `20ca632` 2026-12-23 — MERGE กัน assembly ที่แตกเป็นชิ้นออกก่อนใช้ CHROMID_POLICY
`b9f2228` 2026-12-20 — ให้ array task หนึ่งตัวรันหลาย shard ขนานกันเอง
(`SHARDS_PER_TASK` + `xargs -P`) และเลิกใช้ `srun` กับ shard ย่อย เพราะ
`--array=1-200%40` ที่หัวไฟล์เคยแนะนำถูกคลัสเตอร์ตีกลับ (MaxSubmitPU=30) และ
รันได้จริงทีละ 3 job ซึ่งทำให้งาน 464 shard-ชม. กลายเป็น 6.4 วัน ·
ก่อนหน้า `d8141d7` เลิกฮาร์ดโค้ด `META=data/metadata` มาเรียก `resolve_meta_dir`

### `server/08b_sketch.sh`
**ทำอะไร** ทำ MinHash sketch ของ replicon ล่วงหน้าแบบขนาน เพื่อให้ step05 ใน 09 ไม่ต้อง sketch เอง
**ทำงานยังไง** `srun python _sketch_prepass.py --config ... --shard $SLURM_ARRAY_TASK_ID
--n-shards ${N_SKETCH_SHARDS:-20} --flush-every ${SKETCH_FLUSH_EVERY:-2000}`
เขียน chunk ลง `<metadata_dir>/sketch_cache_k*_s*/` ตาม config (v3 = `data/metadata_v3`)
**Slurm** cpu / cpu40h / 1 cpu / 8G / 06:00:00 / array ไม่มีใน header (ตัวอย่าง `--array=1-20%10`)
**ต้องระวัง** **ไม่ใส่ `--array` จะรันแค่ shard 1 แล้วจบเงียบ ๆ** · `N_SKETCH_SHARDS`
ต้องเท่าขนาด array · อ่าน `replicons.csv` จึงควรรันหลัง 08 MERGE ไม่งั้นได้ sketch
ของตารางที่ยังไม่ผ่าน QC (สคริปต์ไม่เช็กให้) · ครบทุก shard ก่อนค่อย `sbatch 09` ·
**cache ไม่ข้ามเวอร์ชัน** v3 ใช้ `data/metadata_v3` จึง sketch ใหม่หมด ของที่ cache ไว้
ใน `data/metadata` ของ v2 ไม่ถูกใช้ต่อ แม้ replicon จะซ้ำกันก็ตาม
**แก้ล่าสุด** `d8141d7` 2026-12-20 — เรียก `resolve_meta_dir` เพื่อให้บรรทัดตรวจท้ายไฟล์
พิมพ์ path ของเวอร์ชันที่รันจริง ตัวงานเองอ่าน config อยู่แล้วจึงไม่ต้องแก้

### `server/09_cluster_build.sh`
**ทำอะไร** สร้างชุดข้อมูล: cluster → split → fragment (step 4–7) แล้วรัน audit gates
**ทำงานยังไง** `resolve_meta_dir` + `resolve_dataset_dir` แล้ว
`run_pipeline.py --steps ${PIPELINE_STEPS:-4 5 6 7}` แล้ว `_audit_gates.py --dataset-dir "$DATASET_OUT_DIR"
--replicons "$META_DIR/replicons.csv" --min-test-plasmid-replicons ${MIN_TEST_PLASMID_REPLICONS:-300}` ·
`AUDIT_WARN_ONLY=1` เพิ่ม `--warn-only`
**Slurm** cpu / cpu40h / 4 cpu / 128G / 24:00:00
**ต้องระวัง** `PIPELINE_STEPS="6 7"` ข้าม cluster ได้เมื่อ `clusters*.csv` ยังใช้ได้ ประหยัด pairwise ~3 ชม. แต่ถ้าแตะ step04/05 แล้วลืมถอดออกจะได้ cluster เก่าเงียบ ๆ · ลำดับ 07 → 08 ครบสามโหมด → 08b ครบ → 09 · ผลลง `$DATASET_OUT_DIR`
ซึ่งมาจาก config ไม่ใช่ `$DATASET_DIR` (v1) · ที่ N เล็ก gate
`MIN_TEST_PLASMID_REPLICONS` (300) จะไม่ผ่าน (เริ่มผ่านที่ N ~3,500–4,000) ·
`stratify_by` **implement แล้ว** (`step06_split.py:130,147-155`) รับสตริงตัวเดียว
ถ้าใส่ลิสต์จะ raise ที่บรรทัด 131 · `config_v3.yaml` ตั้ง `"genus"` ไว้แล้ว จึง
**ไม่ต้องใส่ `AUDIT_WARN_ONLY=1` ล่วงหน้า** ให้ดู gate ของจริง ·
**`--warn-only` ทำให้ exit 0 ต่อให้ gate ตก** อย่าเอา exit code ไปสรุปว่าผ่าน
**แก้ล่าสุด** `fc80a9d` 2026-12-24 — ให้เลือก step ที่จะรันผ่าน `PIPELINE_STEPS`
`data/metadata/replicons.csv` ตายตัวให้ audit มาใช้ `resolve_dataset_dir` กับ
`resolve_meta_dir` แทน เพราะพอ config ขยับไป v3 build เขียน `dataset_v3`
แต่ audit ไปตรวจ `dataset_v2` ของเดิมแล้วรายงานว่าผ่าน

### `server/10_shard.sh`
**ทำอะไร** แบ่ง test split เป็น FASTA หนึ่งไฟล์ต่อหนึ่ง assembly ให้ 4 เครื่องมือสำเร็จรูป
**ทำงานยังไง** `cd tools-baseline` → `resolve_tools_dirs` → `srun python
shard_by_assembly.py --config "$TOOLS_CONFIG"` เขียน `shards_v3/*.fasta` และ `manifest.csv`
**Slurm** cpu / cpu40h / 2 cpu / 8G / 01:00:00
**ต้องระวัง** ชี้ชุดไหนมาจาก `$TOOLS_CONFIG` (default v3) ไม่ใช่ env — และ
`resolve_tools_dirs` หยุดงานถ้า env กับ config ไม่ตรงกัน · ต้องรันก่อน 11/12/13/16/17 ·
จำนวนแถวใน manifest คือขนาด array (116 ใน v1 · ของ v3 ยังไม่รู้จนกว่าจะรัน) ·
shard ของ v1 อยู่คนละโฟลเดอร์ (`shards/`) จึงไม่ถูกทับอีกแล้ว
**แก้ล่าสุด** `ab6924d` 2026-12-25 — ส่ง `--config` และตรวจ env กับ config ให้ตรงกัน

### `server/19_ph_features.sh` · `tools-baseline/ph_features.py`
**ทำอะไร** รันขั้นสร้างฟีเจอร์ของ PlasmidHunter (Prodigal → DIAMOND) แล้ว**เก็บ
โปรไฟล์ยีนไว้** แทนที่จะทิ้ง เพื่อเอาไปเทรน GaussianNB ใหม่บน split ของเรา
**ทำงานยังไง** `ph_features.py` **import `filter_fasta` กับ `gene_content_profile`
จากแพ็กเกจ PlasmidHunter ที่ติดตั้งไว้** ไม่ได้เขียนใหม่ ฟีเจอร์จึงเหมือนรุ่นที่
เผยแพร่โดยโครงสร้าง · **หนึ่ง call ต่อหนึ่ง array task ไม่ใช่ต่อ shard** —
`19_ph_features.sh` ให้ `foreach_shard` ตัดสินว่า task นี้ได้ shard ไหน แต่ body
แค่ `echo` path ลง `shards.txt` แล้วเรียก python ครั้งเดียวตอนจบ · เขียนลง
`$TOOL_OUT/ph_features/task_NNNNN/` สามไฟล์ `hits.tsv.gz` (`<fragment_id>\t<gene>,...`
เฉพาะ contig ที่มี hit) `dropped.txt` (สั้นกว่า 1 kb) `processed.txt`
(**ทุก fragment ที่อ่าน** มี hit หรือไม่ก็ตาม)
**ต้องระวัง** **ต้องตั้ง `SHARDS_PER_TASK` เอง** — `env.sh:216` ตั้งเป็น 1 เสมอ
และ `foreach_shard` เช็ก `SHARDS_PER_TASK` **ก่อน** `SLURM_ARRAY_TASK_MAX`
(`lib.sh:297`) ถ้าไม่ override array 30 task จะทำแค่ 30 shard จาก 23,305
แล้วรายงาน COMPLETED เงียบ ๆ ซึ่งเกิดขึ้นจริงกับ job 444232 · `processed.txt`
คือสิ่งเดียวที่ทำให้ตรวจความครบได้ — fragment ที่ไม่มี
hit ไม่มีบรรทัดใน `hits.tsv.gz` ถ้าไม่มีไฟล์นี้จะแยก "อ่านแล้วไม่ติด" กับ
"ไม่เคยอ่าน" ไม่ออก · `hits.tsv.gz` **ว่างคือผลลัพธ์** เช็ก `-f` ไม่ใช่ `-s`
ส่วน `processed.txt` ต้องไม่ว่าง · resume ที่ระดับ **task** ไม่ใช่ shard
task ที่ตายต้องทำใหม่ทั้งก้อน ซึ่งเป็นราคาของการ amortise ค่าเปิดฐาน ·
`--array=1-30%3` × 13 CPU — partition `cpu` มี **partition QoS `limit_job_cpu`
ที่ไม่มีใครเห็นจนกว่ามันจะปฏิเสธ**: `MaxSubmitJobsPerUser=30` (array element นับเป็น
job `--array=1-500` จึงถูกปฏิเสธด้วย `QOSMaxSubmitJobPerUserLimit`) และ
`MaxJobsPerUser=3` · บวกเพดาน 40 CPU ของ `cpu40h` → 3 × 13 = 39 CPU
**เพดาน 30 job เป็นของ user ซึ่งเป็นบัญชีร่วม ต้องส่งทีละ split ห้ามส่งพร้อมกัน** ·
ถ้าเปลี่ยนจำนวน array element ต้องลบ `task_*` เดิมทิ้งก่อน ไม่งั้นการแบ่ง slice
เปลี่ยนแล้ว fragment จะซ้ำข้าม task — `fit_plasmidhunter.py` จับได้และหยุด
**ทำไมถึง batch** [วัด บน 20 train shard · 235 contig] หนึ่ง shard ต่อหนึ่ง call
= 54.8 CPU-s · ยี่สิบ shard รวมกัน = 120.0 CPU-s **ต่างกัน 9.1 เท่า** ฟิตสองจุดได้
ค่าคงที่ต่อ call 51.4 CPU-s (ส่วนใหญ่คือโหลดฐาน DIAMOND 1.57 GB) บวก 0.29 CPU-s
ต่อ contig → train 23,305 shard = **355 CPU-ชม. ทีละ shard เทียบกับ ~38 CPU-ชม.
แบบ batch** [ถอด]
**แก้ล่าสุด** (ยังไม่ commit) 2026-12-30 — สร้างใหม่ แล้วรื้อเป็น batch ทันที
หลังวัดค่าคงที่ต่อ call

### `server/11_platon.sh` · `12_mobsuite.sh` · `16_plasme.sh` · `17_plasmidhunter.sh`
**ทำอะไร** รันเครื่องมือสำเร็จรูปหนึ่งตัว ทีละ shard ตลอด**ช่วง**ที่ array task นี้ได้รับ
**ทำงานยังไง** โครงเดียวกันทั้งสี่: setup ที่จ่ายครั้งเดียวต่อ task ถูกยกขึ้นเหนือลูป
(`cuaim_modules` · `cuaim_activate` · เช็ก DB · 12 ค้นแฟลกจาก `mob_recon --help`
· 17 ถามแพ็กเกจว่า DB อยู่ไหน) แล้วนิยาม `run_shard <line> <shard>` → ข้ามถ้ามีผลแล้ว
→ เขียนลง stage dir → `mv` เข้าที่เมื่อสำเร็จ → `timed_tool` เก็บ `runtime.json`
ปิดท้ายด้วย `foreach_shard "$MANIFEST" run_shard` · 11 ใช้ `--characterize` ·
**16 เขียน candidate ว่างให้สองกรณีที่ PLASMe crash แล้วคำตอบยังนิยามได้** คือ
BLASTn ไม่ตรงอะไรเลย (`blastn.csv` + `align.fna` ว่างทั้งคู่ → ตายใน `split_fasta`)
และ Prodigal ไม่คืนโปรตีนบน contig ที่ติด (`align.fna` มีของ แต่ `align.fna.aa` ว่าง
→ DIAMOND ปฏิเสธ query ว่าง → ตายใน `trans_data.contig2sentance`) กรณีหลังเจอที่
shard `GCF_037897505.1` job 443356 — contig 1,969 bp ที่ gff ของ Prodigal ไม่มีแถว CDS
เลย คือชิ้นส่วนไม่มี ORF แบบเดียวกับที่จำกัด representation ฝั่งเรา · **ไม่สร้างแถว
ผลลัพธ์เลียนแบบ PLASMe เอง** เพราะต้องถอด identity/coverage/order/overlap ของเขา
ซึ่งถ้าพลาดคือเทียบกับ baseline ที่เราเขียนเอง
**Slurm** cpu / cpu40h / **4 cpu** / 16G / **array=1-500** throttle ต่างกันรายตัว
(11 `%3` · 16 `%4` · 17 `%2` · 12 `%1` รวม 10 = เพดาน 40 CPU) · เวลา 02:00:00
(11, 12, 17) และ 04:00:00 (16)
**ต้องระวัง** ต้องรัน 10 ก่อน · **หนึ่ง task = หลาย shard** เพราะ `MaxArraySize=1001`
จำกัด**ค่า index** ไม่ใช่จำนวน task และ v3 test มี 5,470 shard — `sbatch --array=2898`
ถูกปฏิเสธตรง ๆ · **ห้ามแก้เป็นเอา assembly มาต่อกันเป็นไฟล์เดียวเพื่อลดจำนวน shard**
job 443009 วัดแล้วว่า mob_recon/PLASMe/PlasmidHunter ให้ผลเท่าเดิมเป๊ะ แต่ **Platon
ไม่เท่า** (`Coverage` 80/80 · `# ORFs` 35/80 · `RDS` 7/80 เพราะ Prodigal เทรนจาก
ทั้งไฟล์) · shard ที่ล้มทำให้ทั้ง task ล้ม resubmit ได้เพราะข้ามของเดิม ·
`SHARD_RANGE="a-b"` ใช้รัน shard ใดก็ได้ด้วยมือแม้เลยเพดาน index · **array 116 ตัว
เคยถูก cpu40h ปฏิเสธ** (`QOSMaxSubmitJobPerUserLimit`) ให้ใช้ `15_tools_serial.sh` แทน ·
16 เช็กสำเร็จจากไฟล์ ไม่ใช่ exit code เพราะ PLASMe exit 0 ตอน error หลายแบบ
และ 16G ใน header น้อยไปสำหรับ DB 12 GB ใช้ค่าของ `submit_all` (32G)
**แก้ล่าสุด** ทั้งสี่ `53bd3bc` 2026-12-27 — เปลี่ยนเป็นหนึ่ง task หลาย shard
ยก setup ขึ้นเหนือลูป และลด CPU ต่อ task จาก 8 เป็น 4

### `server/13_smoke_tools.sh`
**ทำอะไร** ด่านตรวจก่อนรันเครื่องมือเต็ม: รันทั้งสี่ตัวบน 20 fragment แล้วยืนยันว่ากฎ
offline ของ Platon (accuracy) และ PLASMe (balance) ตรงกับที่เครื่องมือรายงานเอง
**ทำงานยังไง** 6 ขั้น สร้าง `smoke.fasta` → รันสี่เครื่องมือ → เลือก 2 shard ที่มี
plasmid และใหญ่พอ รัน Platon ทั้งสองโหมด → `verify_platon_modes.py`,
`verify_plasme_modes.py`, ตรวจ schema ของ PlasmidHunter
**Slurm** cpu / cpu40h / 8 cpu / 16G / 03:00:00
**ต้องระวัง** ต้องรัน 10 ก่อน · ต้องผ่านก่อน 14 (`submit_all` ผูก `afterok`) ·
`rm -rf` โฟลเดอร์ smoke เดิมทุกครั้ง · `make_smoke_fasta.py` รับ `--config "$TOOLS_CONFIG"`
แล้วตั้งแต่ 2026-12-25 ส่วนอีก 5 ขั้นอ่าน shard จาก `$SHARD_DIR` ของ env ·
**ห้ามใช้ `head` ในท่อที่เลือก shard** (บรรทัด 134/143) `head` ปิดท่อทันทีที่ได้ครบ
ทำให้ `sort` โดน SIGPIPE และ `set -o pipefail` ฆ่าทั้งสคริปต์ — ไม่เกิดกับ manifest
116 บรรทัดของ v1 แต่ฆ่า job 443359 ด้วย exit 141 บน 5,470 บรรทัดของ v3 ใช้
`sed -n '1,2p'` ซึ่งอ่าน stream จนจบ
**แก้ล่าสุด** `6a2ae41` 2026-12-29 — เปลี่ยน `head -2` เป็น `sed -n '1,2p'` สองที่ ·
ก่อนหน้า `ab6924d` 2026-12-25 — ส่ง `--config` ให้ `make_smoke_fasta.py`

### `server/14_collect_score.sh`
**ทำอะไร** รวมผลสี่เครื่องมือเป็นตารางระดับ fragment แล้วให้คะแนนด้วย metric
ชุดเดียวกับ baseline ที่ retrain
**ทำงานยังไง** `collect_{platon,mobsuite,plasme,plasmidhunter}.py` → `score_tools.py`
→ `collect_runtime.py` (ขั้นสุดท้ายล้มได้โดยไม่ fail)
**Slurm** cpu / cpu40h / 4 cpu / 16G / 01:00:00
**ต้องระวัง** collector ล้มถ้า shard ไม่ครบ (ตั้งใจ) · ทั้ง 6 คำสั่งส่ง
`--config "$TOOLS_CONFIG"` แล้ว ผลจึงลง `results_dir` ของ config นั้น (v3 → `results_v3/`)
**ไม่ทับ `baseline/results_mixed/` ของ v1 อีกแล้ว** · `resolve_tools_dirs` หยุดงาน
ถ้า env กับ config ไม่ตรงกัน
**แก้ล่าสุด** `ab6924d` 2026-12-25 — ส่ง `--config` ทุกคำสั่งและเลิกฮาร์ดโค้ด results_mixed ·
ก่อนหน้า `9fb95d6` 2026-11-02

### `server/15_tools_serial.sh`
**ทำอะไร** รันทุก shard ของเครื่องมือหนึ่งตัวใน job เดียว แทน array
**ทำงานยังไง** รับ `platon|mobsuite|plasme|plasmidhunter|blastn` → แบ่ง manifest เป็น
`TOOL_BLOCKS` (default `PAR x 8`) ก้อนติดกัน → `xargs -P $PAR` เรียก 11/12/16/17/18
ก้อนละครั้งด้วย `SHARD_RANGE="first-last"` → log ก้อนละไฟล์ชื่อตามบรรทัดเริ่มต้น
**Slurm** cpu / cpu40h / 40 cpu / 64G / 2-00:00:00
**ต้องระวัง** ต้องรัน 10 ก่อน · `#SBATCH` ของสคริปต์ลูกถูกเมิน เวลาจริงคือของ job รวม ·
**นี่คือทางเดียวที่รัน v3 ได้** เพราะ cpu40h ปฏิเสธ array เกิน **30 element**
ด้วย `QOSMaxSubmitJobPerUserLimit` (วัดด้วย bisect 2026-12-27: 30 ผ่าน 31 ไม่ผ่าน)
และ v3 test มี 5,470 shard · **ส่งเป็นก้อนไม่ใช่ทีละ shard** เพราะ 11/12/16/17
ยก setup ขึ้นเหนือลูปแล้ว ถ้าเรียกทีละ shard จะจ่าย setup 5,470 รอบ ·
`CPUS_PER_TOOL` **ถูกคำนวณใหม่ที่นี่เป็น `CPUS / PAR`** เพราะ env.sh ตั้งมันจาก
`SLURM_CPUS_PER_TASK` ซึ่งในที่นี้คือ 40 ทั้งก้อน ไม่ใช่โควตาของ shard เดียว ·
PLASMe ไม่ถูกหรี่เหลือ 2 อีกแล้ว — probe วัด peak RSS ได้ 2.0–2.1 GiB ต่ำกว่า Platon
ที่ 3.4 GiB · ส่งซ้ำจะทำเฉพาะ shard ที่ขาด แต่ก้อนที่ล้มจะหยุดทั้งก้อน
**แก้ล่าสุด** 2026-12-30 — เพิ่ม `blastn` เข้า dispatch ชี้ `server/18_blastn.sh`

### `server/18_blastn.sh`
**ทำอะไร** รันขั้นแรกของ PLASMe อย่างเดียว คือ `blastn` กับสำเนา PLSDB แล้วหยุด
ไม่ทำ prodigal ไม่ทำ diamond ไม่เข้า transformer
**ทำงานยังไง** โครงเดียวกับ `16_plasme.sh` — `foreach_shard` → stage dir →
`timed_tool` → ย้าย `blastn.csv` กับ `runtime.json` เข้า `$TOOL_OUT/blastn/<shard>/`
→ `touch .done`
**Slurm** cpu / cpu40h / 4 cpu / 16G / 04:00:00 (รันผ่าน `15_tools_serial.sh blastn`
ซึ่ง `#SBATCH` ของไฟล์นี้จะถูกเมิน)
**ต้องระวัง** **คำสั่ง blastn ถูกคัดลอกจาก `PLASMe.py:189` ห้ามเติม flag**
ไม่มี `-evalue` ไม่มี `-perc_identity` ไม่มี `-max_target_seqs` ถ้าเติมแล้วตัวเลข
จะไม่ใช่ขั้นแรกของ PLASMe อีกต่อไป · `blastn.csv` ว่างคือผลลัพธ์ ไม่ใช่ความล้มเหลว
ต่างจาก 16 ที่ PLASMe crash กับเคสนี้ · ใช้ `.nsq` เป็นตัวตรวจว่าฐานถูกสร้างแล้ว
ไม่ใช่ `.dmnd` เพราะไม่ได้ใช้ diamond · **ห้ามใส่ชื่อโปรแกรมหลัง `--` ของ
`timed_tool`** เพราะ `run_tool` เอา label (อาร์กิวเมนต์ที่ 2) ไป `command -v` เอง
ถ้าใส่ `blastn` ซ้ำ มันจะกลายเป็น positional argument ตัวแรกแล้ว exit 1
(job 444212 ล้มทั้ง 80 ก้อนเพราะเรื่องนี้)
**แก้ล่าสุด** 2026-12-30 — สร้างใหม่

### `tools-baseline/collect_blastn.py`
**ทำอะไร** รวม `blastn.csv` ทุก shard เป็นตารางระดับ fragment
`predictions_blastn_<split>.csv`
**ทำงานยังไง** อ่าน `fragment_index_<split>.csv` เอาความยาวต่อ fragment →
วนทุก shard ใน manifest → บรรทัดแรกของแต่ละ query คือ best hit →
`identity = field3/100` · `coverage = field4 / ความยาว fragment` → กรอง
`coverage <= MIN_COV` → join กลับเข้า index
**ต้องระวัง** **สามอย่างลอกมาจาก PLASMe ห้ามเปลี่ยน** (1) best hit คือบรรทัด
**แรก** ที่ blastn พิมพ์ ไม่ใช่ตัวที่ identity สูงสุด ตาม `PLASMe.py:253-256`
(2) ตัวหารของ coverage คือความยาวของ contig เอง ไม่ใช่ของ reference
(3) `MIN_COV = 0.0` ไม่ใช่ 0.15 เพราะ `PLASMe.py:571` ส่ง 0.0 มาจาก CLI ทับ default
ใน signature — ถ้าใช้ 0.15 ตารางจะไม่ตรงกับ `predictions_plasme_*.csv` ·
**ไม่ได้ทำ** คอลัมน์ `order` กับ `overlap` เพราะไม่มีกฎไหนที่ให้คะแนนจากตารางนี้ใช้
ถ้าเพิ่มทีหลังต้องไม่ทำให้สามคอลัมน์แรกเปลี่ยน · shard ที่ไม่มี `.done` เป็น FATAL
**แก้ล่าสุด** 2026-12-30 — สร้างใหม่

### `server/18_zou.sh`
**ทำอะไร** retrain baseline ของ Zou et al. 2022 (6-mer MLP)
**ทำงานยังไง** `cd baseline && srun python run_zou_mixed.py --config "$BASELINE_CONFIG"
${ZOU_ARGS:-}` เช็กว่ามี train/val/test ครบใน `$DATASET_DIR` ก่อน · cache 6-mer ที่
`<cache_dir>` ของ config (v3 → `baseline/cache_v3/`)
**Slurm** cpu / cpu40h / 16 cpu / 64G / 08:00:00
**ต้องระวัง** ส่ง `--config "$BASELINE_CONFIG"` แล้ว (default `baseline/config_v3.yaml`)
ผลจึงลง `results_v3/` ไม่ทับ `results_mixed/` · จะ retrain บน v1 ต้องตั้งทั้ง
`BASELINE_CONFIG=.../baseline/config.yaml` และ `DATASET_DIR="$DATASET_V1_DIR"` **พร้อมกัน**
เพราะ precheck อ่าน env ส่วนตัวโมเดลอ่าน config · v3 7.8 Gbp เทียบ v1 2.4 Gbp
รอบแรกที่ยังไม่มี cache จึงนานกว่าราวสามเท่า อาจชน 8 ชม. — ส่งซ้ำได้ cache จะถูกใช้ต่อ
**แก้ล่าสุด** `ab6924d` 2026-12-25 — ส่ง `--config` และเลิกฮาร์ดโค้ด results_mixed ·
ก่อนหน้า `9aaba4a` 2026-11-02

### `server/19_composition.sh`
**ทำอะไร** รัน composition baseline ห้าตัว (gc_only, ori_only, gc+ori, kmer5,
kmer5+gc+ori) บนชุดปัจจุบัน
**ทำงานยังไง** `cd baseline` → เช็ก train/val/test ครบใน `$DATASET_DIR` →
`srun python run_composition.py --config "$BASELINE_CONFIG" ${COMPOSITION_ARGS:-}`
→ `ls` ผลใน `results_dir` ของ config
**Slurm** cpu / cpu40h / 16 cpu / 64G / 24:00:00
**ต้องระวัง** **สคริปต์ใหม่ 2026-12-25 ยังไม่เคยรัน** · 24 ชม. ตั้งเผื่อไว้เพราะ
ไม่มีใครเคยจับเวลางานนี้บน 7.8 Gbp (v1 รันบนแล็ปท็อป) ลดลงได้เมื่อมีตัวเลขจริง ·
resumable ผ่าน cache `comp_kmer5_<split>.npy` / `comp_aux_<split>.npy` ต่อ split ·
**ไม่รวม PlasFlow กับ PlasClass** สองตัวนั้นรันครั้งสุดท้ายบนชุด 5-kb เดิม
(`baseline/results/`) ไม่เคยรันบนชุดความยาวผสม และ `prepare_features.py` ยังเข้ารหัส
เป็น `(n_fragments, 5000)` อยู่ จะเอาขึ้น v3 ต้องตัดสินใจแยก
**แก้ล่าสุด** `ab6924d` 2026-12-25 — สร้างไฟล์ · ข้อความ "จะเอาขึ้น v3 ต้องตัดสินใจแยก"
ยังถูก แต่การตัดสินใจนั้นเกิดแล้ว ดู `server/19b_mixed_baselines.sh`

### `server/19b_mixed_baselines.sh`
**ทำอะไร** รัน PlasClass กับ PlasFlow รุ่นความยาวผสมบนชุด v3 ทั้งนับ k-mer และเทรน
**ทำงานยังไง** `cd baseline` → เช็ก train/val/test ครบใน `$DATASET_DIR` → สามเฟส:
`run_plasclass_mixed.py --counts-only` (canonical k=3..7) → `run_plasflow_mixed.py
--counts-only` (non-canonical k=5,6,7) → เทรนทั้งสองตัวจาก cache เดียวกัน →
`ls` ผลใน `results_dir` ของ config
**Slurm** cpu / cpu40h / 16 cpu / 96G / 2-00:00:00
**ต้องระวัง** **สคริปต์ใหม่ 2026-12-30 ยังไม่เคยรัน** · แยกเฟสนับออกจากเฟสเทรน
เพราะการนับคือส่วนที่อ่าน FASTA ครบ 7,777.6 Mbp และใช้ร่วมกันทั้งสองโมเดล
งานที่ตายตอนเทรนจะได้ไม่ต้องนับใหม่ · cache เป็น uint32 หนาแน่น 32,456 คอลัมน์รวม
= **45.8 GiB** สำหรับสาม split [ถอด: 32456 × 4 ไบต์ × 378,592] อย่าวาง `cache_dir`
ไว้บนโควตา home · **2 วันเป็นค่าเดา** ไม่มีใครจับเวลา `count_kmers_one` บน 7.8 Gbp
และ PlasFlow 50,000 step × 3 โมเดลไม่เคยรันบนชุดความยาวผสม ชนกำแพงแล้วส่งซ้ำได้เลย
เพราะทั้งสองเฟส resume ได้ · ต้องส่งด้วย `--account="$CUAIM_ACCOUNT"` ถ้าไม่ผ่าน
`submit_all.sh`
**แก้ล่าสุด** `04bddcd` 2026-12-30 — สร้างไฟล์

### `server/20_esm_embed.sh`
**ทำอะไร** สร้าง ESM-2 embedding ของทุก ORF ของทุก fragment ทีละ shard
**ทำงานยังไง** `CONFIG="${ESM_CONFIG:-config_server.yaml}"` → เช็ก GPU ด้วย `nvidia-smi`
และ `torch.cuda` → `_shard_plan.py --pending-only` หา shard ที่ยังไม่มี cache →
`srun extract_features.py` ต่อ shard (อ่านรายการผ่าน fd 3 และ `</dev/null` เพราะ
srun กิน stdin)
**Slurm** gpu / gpu40g / gpu:7g.40gb:1 / 16 cpu / 60G / 08:00:00
**ต้องระวัง** **default ชี้ v1** ทำ v2/v3 ต้อง `ESM_CONFIG=...` และสี่ path ใน config นั้น
ต้องขยับพร้อมกัน ลืมแล้วใช้ cache v1 **เงียบ ๆ** · เกิน 8 ชม. ให้ submit ใหม่
คำสั่งเดิม มันข้าม shard ที่มี cache · บรรทัดสรุปท้ายไฟล์ `du -sh .../cache_server`
ฮาร์ดโค้ด v1
**แก้ล่าสุด** `61f7c75` 2026-12-10 — ขอ gpu40g แค่แปดชั่วโมง ซึ่งเป็นเพดานของมัน

### `server/21_esm_merge.sh`
**ทำอะไร** รวม embedding รายชาร์ดเป็นหนึ่ง cache ต่อ split
**ทำงานยังไง** `srun python merge_shards.py --config "$CONFIG" ${KEEP:+--keep-shards}`
**Slurm** cpu / cpu40h / 4 cpu / 32G / 02:00:00
**ต้องระวัง** ต้องให้ 20 ครบทุก shard ก่อน · default ชี้ v1 เหมือน 20 ต้องส่ง
`ESM_CONFIG` ตัวเดียวกัน · บรรทัดท้าย `ls -la cache_server/` ฮาร์ดโค้ด v1 และอาจทำให้
สคริปต์ exit ≠ 0 หลัง merge สำเร็จแล้ว ซึ่งจะทำให้ `afterok` ของ 22 ไม่ทำงาน
**แก้ล่าสุด** `8ed6630` 2026-10-26

### `server/22_esm_train.sh`
**ทำอะไร** เทรน ESM-2 + attention pooling (4 variant × 2 regime × 5 seed) แล้วสรุปเทียบ baseline
**ทำงานยังไง** `verify_components.py` → `_regression_check.py` (ข้ามด้วย `SKIP_REGRESSION=1`)
→ `train_eval.py --device cuda` → `summarize.py` → `capture_environment.py`
**Slurm** gpu / gpu40g / gpu:7g.40gb:1 / 16 cpu / 60G / 08:00:00
**ต้องระวัง** ต้องให้ 21 เสร็จก่อน · default ชี้ v1 ต้องตั้ง `ESM_CONFIG` ให้ตรงกับ 20/21 ·
resume ได้ที่ระดับคู่ variant/regime (`results_dir/partial`) · `summarize.py` อ่าน
`baseline_dir` ของ config จึงต้องมีผล baseline ที่ path นั้นก่อน
**แก้ล่าสุด** `8dbe4fe` 2026-12-12 — จับคู่ genus ข้ามคลาส และเลิกให้สามสคริปต์อธิบาย build ของ v1

### `server/23_plasme_pc.sh`
**ทำอะไร** สร้างคลังโปรตีน-คลัสเตอร์ที่ transformer ของ PLASMe อ่าน จาก plasmid ใน
train split ของเราเท่านั้น (กันการรั่วจาก PLSDB)
**ทำงานยังไง** 3 ขั้น แต่ละขั้นข้ามถ้ามีผลแล้ว: `make_ref_proteins.py` →
prodigal ขนานบน chunk → `build_pc_db()` (diamond + mcl)
**Slurm** cpu / cpu40h / 16 cpu / **128G** / 08:00:00 — **ไม่มี `--account`** ชื่อบัญชีจริง
คือ `g_naruemon` ไม่ใช่ `naruemon` ที่เคยฮาร์ดโค้ดไว้ ซึ่งทำให้ `sbatch` ถูกปฏิเสธด้วย
`Invalid account or account/partition combination` ตั้งแต่ submit
**ต้องระวัง** `#!/bin/bash` ไม่ใช่ `-l` และต้องมี `PROJECT` ใน environment ก่อน submit ·
ไม่เรียก `cuaim_modules` · **ต้องลง `mcl`/`mcxload` ใน `$ENV_PLASME` เอง** ·
`META` default เป็น `data/metadata_v3/replicons_split_v3.csv` และ **ตรวจว่าไฟล์มีจริง
ก่อนเริ่ม** ถ้าจะใช้ชุดอื่นสั่ง `META=<path>` (ก่อน 2026-12-25 ฮาร์ดโค้ด v2 ไว้ ซึ่งจะสร้าง
คลังจาก train split ของ v2 เงียบ ๆ เพราะไฟล์นั้นยังอยู่) · ข้ามขั้น 1 ถ้ามี
`ref_*.fna` อยู่แล้วแม้ train split จะเปลี่ยน ต้องลบ `pc/` เอง
`STOP_AFTER=1` หรือ `STOP_AFTER=2` จบงานหลังขั้นนั้น — `23b_plasme_pc_probe.sh`
ใช้ `STOP_AFTER=2` เพื่อเอา `ref_protein.faa` โดยไม่ต้องจ่ายค่าขั้น 3 ·
**`--mem` ต้องเป็น 128G ไม่ใช่ 64G** probe (job 444548) วัดว่า diamond all-vs-all
บนโปรตีนจริง 1,647,578 ตัวจะใช้ RSS ราว 50 GB — 64G ที่เขียนไว้เดิมจะถูก OOM kill ·
**ขั้น 3 ยัด stub ของ `sklearn.metrics` เข้า `sys.modules` ก่อน import** เพราะ
`train_pc_model.py` import sklearn ไว้บนหัวไฟล์สำหรับ `train()` แต่ `$ENV_PLASME`
ไม่มี sklearn (job 444575 ตายใน 12 วินาทีเพราะเรื่องนี้) · `build_pc_db()` ใช้แค่
`os` กับ `subprocess` · stub **raise ถ้าถูกเรียกจริง** ถ้าจะรัน `train()` ต้องลง
sklearn จริงก่อน · หมายเหตุอีกข้อ: torch ใน `$ENV_PLASME` เป็น **2.5.1+cpu**
ขั้น `train()` จะรันบน CPU ถ้าไม่เปลี่ยน
**แก้ล่าสุด** `05b601e` 2026-12-25 — ชี้ตาราง split ไปที่ v3 และ fail เร็วถ้าไม่มีไฟล์ ·
`80df2c6` 2026-12-31 — เพิ่ม `STOP_AFTER` · `4455553` 2026-12-31 — ลบ
`--account=naruemon` ที่ทำให้ submit ไม่ผ่าน

### `server/23b_plasme_pc_probe.sh`
**ทำอะไร** วัดราคาของขั้น `build_pc_db()` ซึ่งเป็นขั้นเดียวในการ retrain PLASMe
ที่ยังไม่เคยรู้ทั้งเวลาและหน่วยความจำ โดยวัดบน subset แล้ว extrapolate แทนที่จะ
ส่งงานเต็มไปแบบไม่รู้อะไรเลย
**ทำงานยังไง** เรียก `STOP_AFTER=2 bash 23_plasme_pc.sh` ให้ได้ `ref_protein.faa`
(ผลจริง ไม่ใช่ของชั่วคราว รันเต็มทีหลังจะข้ามขั้นนี้) → ตัด subset 50k/100k/200k/400k
โปรตีนด้วย **awk แบบ stride** ไม่ใช่เอาหัวไฟล์ เพราะโปรตีนที่อยู่ติดกันมาจาก
replicon เดียวกัน → `diamond makedb` + `diamond blastp` all-vs-all ด้วย flag
เดียวกับ `build_pc_db()` (`-f 6 --sensitive`) วัดด้วย `/usr/bin/time -v` →
`mcxload` + `mcl -I 2.0` บน K ใหญ่สุด · เขียน `pc/probe/summary.tsv` ต่อท้าย
ทีละแถวที่วัดเสร็จ
**Slurm** cpu / cpu40h / 16 cpu / 128G / 2-00:00:00 — ไม่มี `--account` ตามสคริปต์
ตัวอื่นที่ submit ผ่าน
**ต้องระวับ** resume ได้ — K ไหนมี `hits_<K>.tsv` แล้วข้าม · `awk '$1!=$2 {print $1, $2, $11}'`
ลอก `build_pc_db()` ซึ่งใช้ `l[10]` = **คอลัมน์ 11 คือ e-value** ไม่ใช่ bitscore
ถ้าโค้ดต้นทางเปลี่ยนต้องตามแก้ · `KS=` เปลี่ยนชุด subset ได้ · ตัวเลขที่ออกมาเป็น
ข้อมูลดิบ **ไม่ใช่คำตอบ** ต้อง fit log(วินาที) กับ log(K) เอง
**แก้ล่าสุด** `80df2c6` 2026-12-31 — สร้างใหม่ · `4455553` 2026-12-31 — ลบ
`--account` ที่ลอกมาจาก `23_plasme_pc.sh`

### `server/23c_plasme_vec_probe.sh`
**ทำอะไร** วัดว่า `ntseq2vector()` ของ PLASMe **ทิ้ง fragment ไปกี่เปอร์เซ็นต์**
บนตัวอย่างจาก test ก่อนจ่าย ~115 CPU-ชม. รันทั้ง 378,592 ชิ้น และเป็นตัวทดสอบ
แผน environment ของขั้นที่เหลือไปในตัว
**ทำงานยังไง** 3 ขั้น แต่ละขั้นข้ามถ้ามีผลแล้ว: สุ่ม `N` (default 5000) fragment
จาก `dataset_v3/test.csv` **แบ่งตามสัดส่วน label** `random_state=20261231` เขียนเป็น
`vec_probe/sub_test.fna` + `.labels.tsv` → เรียก `ntseq2vector()` ของเขาตรง ๆ
(`vec_len=400`) จับเวลา wall → อ่าน `out/sentence_id.list` เทียบกับที่สุ่มมา
พิมพ์อัตราที่รอด/หลุด **แยกตาม label และตาม quartile ของความยาว** กับสถิติว่า
แต่ละประโยคมีโปรตีนกี่ตัวและติด PC กี่ตัว
**Slurm** cpu / cpu40h / 16 cpu / 64G / 04:00:00 — ไม่มี `--account`
**ต้องระวัง** **รันใน `$ENV_ML` ไม่ใช่ `$ENV_PLASME`** แล้ว **append**
`$ENV_PLASME/bin` เข้า PATH เพื่อเอา diamond (append ไม่ใช่ prepend ไม่งั้น python
ของ `$ENV_PLASME` จะมาบัง) — `$ENV_ML` มี sklearn 1.7.2 และ torch 2.5.1+**cu124**
จึงไม่ต้องใช้ stub แบบขั้น 3 ของ `23_plasme_pc.sh` · `ntseq2vector()` **เขียนไฟล์
ข้างอินพุต** (`.0`–`.15`, `.aa`, `.aa.blastp`, `.aa.aa_count`) อินพุตจึงต้องอยู่ใน
`vec_probe/` ไม่ใช่ในโฟลเดอร์ dataset · ค่าในประโยค: `0` = padding, `1` = มีโปรตีน
แต่ไม่ติด PC, `>=2` = PC id + 2 · ต้องมี `pc/db/prot.p2a` กับ `prot_db.dmnd`
จาก `23_plasme_pc.sh` ก่อน · `N=` `SPLIT=` เปลี่ยนได้
**แก้ล่าสุด** `01f40f2` 2026-12-31 — สร้างใหม่

### `server/24_plasme_vec.sh`
**ทำอะไร** แปลง fragment ของเราเป็น "ประโยค" ของ protein-cluster id ซึ่งเป็น input
จริงที่ transformer ของ PLASMe กิน — **รันทีละชุด** ชุดละหนึ่ง job
**ทำงานยังไง** 3 ขั้น: ขั้น 1 แยก fasta ของ v3 เป็น 5 ไฟล์ตาม split × label
(`train_pos` 56,581 · `train_neg` 200,686 · `val_pos` 13,147 · `val_neg` 47,513 ·
`test` 60,665 รวมสองคลาส เพราะ `predict()` อ่านโฟลเดอร์เดียว) ทำครั้งเดียวแล้วข้าม →
ขั้น 2 เรียก `ntseq2vector()` ของเขาบน `SET` ที่สั่ง (`vec_len=400`) จับเวลา wall →
ขั้น 3 รายงานว่าชุดนั้นเข้ารหัสได้กี่ชิ้น หลุดกี่ชิ้น และสถิติความยาวประโยค
**Slurm** cpu / cpu40h / 16 cpu / 128G / 2-00:00:00 — ไม่มี `--account`
**ต้องระวัง** **ต้องสั่ง `SET=` เสมอ** ไม่มี default (`:?` จะ fail ทันที) ·
**รันใน `$ENV_ML` แล้ว append `$ENV_PLASME/bin` เข้า PATH** เอา diamond
(append ไม่ใช่ prepend) — ไม่ต้องใช้ sklearn stub แบบ `23_plasme_pc.sh` ·
ขั้น 1 แยก fasta ด้วยการอ่านทีละบรรทัดไม่ใช่ SeqIO เพราะ header เป็น
`>fragment_00000014` เปล่า ๆ และเขียนลง `.fna.tmp` แล้วค่อย `os.replace`
**เพราะขั้น 1 ข้ามเมื่อครบทั้งห้าไฟล์** ไฟล์ที่ขาดครึ่งจะถูกนับว่าเสร็จ ·
`ntseq2vector()` **เขียนไฟล์ข้างอินพุต** (`.0`–`.15`, `.aa`, `.aa.blastp`,
`.aa.aa_count`) อินพุตจึงอยู่ใน `vec/` ไม่ใช่โฟลเดอร์ dataset ·
**fragment ที่โปรตีนไม่ติดอะไรใน PC db หายออกจากผลลัพธ์ทั้งชิ้น** ไม่ได้เป็นประโยคว่าง
job 444803 วัดได้ 1.32% บน test · ค่าในประโยค: `0` = padding, `1` = มีโปรตีนแต่ไม่ติด PC,
`>=2` = PC id + 2 · ต้องมี `pc/db/prot.p2a` กับ `prot_db.dmnd` ก่อน
**แก้ล่าสุด** `7262dc4` 2027-01-01 — สร้างใหม่

### `baseline/plasme_arch/train_plasme.py`
**ทำอะไร** เทรน transformer ของ PLASMe บนประโยค v3 ของเรา **พร้อมเลือก epoch ที่ดีที่สุด
ด้วย validation MCC** แทน `train()` ของเขาที่เซฟแค่ epoch สุดท้าย
**ทำงานยังไง** `load_dir()` อ่าน `sentence.feat` คู่กับ `sentence_id.list` และ
**ตรวจว่าจำนวนตรงกัน** → ซ้อน train_pos บน train_neg แล้วสร้าง label จากว่ามาจาก
โฟลเดอร์ไหน (เหมือน `train()` ของเขาเป๊ะ) → `batches()` batch 256 → `Transformer`
จาก `tools/PLASMe/trans_model.py` ตัวเดียวกับที่เขาใช้ → ลูป 30 epoch เก็บ
`best_state` ไว้ใน RAM เมื่อ validation MCC ที่ threshold 0.5 ดีขึ้น → เซฟ
`model.pt` (epoch ที่ดีที่สุด) `last.pt` `history.csv` `val_logit_best.npy`
`val_id.txt` `summary.json`
**ต้องระวัง** **ไม่ได้แก้ `train_pc_model.py`** ของเขา เป็นไฟล์แยกเพื่อให้เห็นชัดว่า
เบี่ยงตรงไหน — สี่ข้อ: 30 epoch (ลายเซ็นเขา 30 แต่ `__main__` เขา 5 ขัดกันเอง) ·
เลือก best epoch · seed `20270102` (ของเขาไม่ seed) · val loader ไม่ shuffle
(ของเขา shuffle ซึ่งไม่กระทบตัวเลขแต่ทำให้รันซ้ำไม่เหมือนเดิม) ·
hyperparameter ที่เหลือ**ตรงกับ `reset_model()` ของเขาทุกตัว** embed 512 ·
1 layer · 8 head · forward_expansion 4 · dropout 0.1 · max_len 400 · Adam 1e-3 ·
BCEWithLogitsLoss · pad id 0 · vocab = `len(pc2wordsid) + 2` ·
**ตรวจว่า `pc2wordsid.dict` ของทั้งห้าชุดเหมือนกัน** ถ้าต่างจะหยุดทันที เพราะ
token id จะเลื่อนทั้งกระดาน · `best_state` ต้อง `.clone()` เพราะ `state_dict()`
คืน tensor ตัวจริงที่ `optimizer.step()` รอบถัดไปจะเขียนทับ · MCC ที่ threshold
ดีที่สุดถูก**รายงานแต่ไม่ใช้เลือก** เพื่อให้ epoch ที่เลือกเป็น epoch ที่ threshold
ของ PLASMe เองจะเลือก
**แก้ล่าสุด** `38eac70` 2027-01-02 — สร้างใหม่

### `server/25_plasme_train.sh`
**ทำอะไร** job GPU ที่เทรน PLASMe บน v3 แล้วทำนาย test / val_pos / val_neg
**ทำงานยังไง** ขั้น 1 เรียก `train_plasme.py` (ของเรา) → ขั้น 2 เรียก
`predict()` ของเขาตรง ๆ บนสามโฟลเดอร์ ได้ `<set>.pred.tsv` คอลัมน์
`fragment_id  pred  logit` · ทั้งสองขั้นข้ามถ้ามีผลแล้ว
**Slurm** gpu / gpu40g / `gpu:7g.40gb:1` / 16 cpu / 60G / 08:00:00 — ไม่มี `--account`
**ต้องระวัง** **รันใน `$ENV_ML` ไม่ใช่ `$ENV_PLASME`** เพราะ torch ของ `$ENV_PLASME`
เป็น build `+cpu` · ต้องเรียก `cuaim_modules gpu` ไม่ใช่ `cuaim_modules` เฉย ๆ
ถึงจะโหลด `$MODULE_CUDA` · ไม่ต้องต่อ PATH ไปหา diamond เพราะขั้นนี้ไม่ใช้ ·
ต้องมีครบทั้งห้าชุดจาก `24_plasme_vec.sh` ก่อน ตรวจแล้ว fail เร็วถ้าขาด ·
ผลลงที่ `baseline/plasme_arch/model_v3` เปลี่ยนด้วย `PLASME_TRAIN_OUT=` ·
`EPOCHS=` เปลี่ยนจำนวนรอบได้ · **เพดาน 8 ชม. เป็นของ QoS `gpu40g`** ส่วนเวลาที่
คาดคือ ~16 นาที ซึ่งเป็น **[เดา]** จาก 9.6 PFLOP ที่สมมติ 10 TFLOPS
**แก้ล่าสุด** `38eac70` 2027-01-02 — สร้างใหม่

### `analysis/plasme_retrain_vs_stock.py`
**ทำอะไร** เทียบ PLASMe ที่ retrain บน v3 ของเรา กับ PLASMe ตัวสำเร็จรูป
บนชุด test เดียวกัน ด้วยกติกาเดียวกัน
**ทำงานยังไง** อ่าน `dataset_v3/test.csv` เป็นแกน → join
`baseline/results_v3/predictions_plasme_test.csv` แล้วคิดทั้งสามนโยบายที่เขาแถมมา
(`pred_high_sensitivity` `pred_balance` `pred_high_precision`) → join
`model_v3/test.pred.tsv` ของตัว retrain → คิด threshold ที่ดีที่สุด**จาก validation
เท่านั้น** (`val_pos.pred.tsv` + `val_neg.pred.tsv`) แล้วรายงานทั้งที่ 0.5 และที่
threshold นั้น · ใช้ `binary_metrics()` กับ `replicon_metrics()` จาก
`baseline/baselines/metrics.py` ไม่ได้เขียนสูตรใหม่ · พิมพ์อย่างเดียว ไม่เขียนไฟล์
**ต้องระวัง** **เติม 0.0 ให้ fragment ที่ไม่ถูกรายงานทั้งสองฝั่ง** ตามนโยบาย
"ไม่ถูกรายงาน = chromosome" แล้ว**พิมพ์จำนวนที่เติมออกมาด้วย** เพราะรูโหว่ของ
สองฝั่งคนละที่มา (BLASTn ไม่ติด กับ ntseq2vector ไม่เจอ PC) · จับ fragment_id ซ้ำ
และจำนวนแถวหลัง join ไม่ตรง แล้วหยุดทันที · **threshold จูนจาก validation ห้ามจาก
test** · ต้องรัน `25_plasme_train.sh` ให้จบก่อน ไม่งั้นจะข้ามครึ่งหลังไป
**แก้ล่าสุด** `<pendingC>` 2027-01-02 — สร้างใหม่

### `server/30_report.sh`
**ทำอะไร** สร้างรายงาน markdown รวมสถิติ dataset, GC-signal และตารางผลทั้ง baseline และ ESM-2
**ทำงานยังไง** `analysis/dataset_stats.py` → `analysis/gc_signal.py` (ข้ามได้) →
`analysis/dump_tables.py | tee server/logs/report_<วันที่>.md` · env `DATASET_DIR`
`ESM_RESULTS` `ESM_CACHE` `BASE_RESULTS` `REPLICONS_CSV`
**Slurm** cpu / cpu40h / 4 cpu / 16G / 02:00:00
**ต้องระวัง** **default ทั้งสี่เป็น v3 แล้ว** (`dataset_v3` `results_v3` `cache_v3`
`results_v3`) ตั้งใหม่ได้ทุกตัวถ้าจะทำรายงานของรุ่นเก่า · ก่อน 2026-12-25 default เป็น v1
และ `dataset_stats.py` ถูกเรียก**โดยไม่ส่ง `--dataset`** เลย ส่วน dataset ของรายงานจึงเป็น
v1 เสมอโดยไม่มีอะไรบอก — ตอนนี้ส่ง `--dataset "$DATASET_DIR"` แล้ว · `dataset_stats.py`
ยังมี `DEFAULT_DATASET = dataset_mixed` อยู่ ใครเรียกตรง ๆ โดยไม่ส่ง flag ยังได้ v1
**แก้ล่าสุด** `05b601e` 2026-12-25 — เปลี่ยน default ทุกตัวเป็น v3 และส่ง --dataset ·
`93ce29c` 2026-12-30 — ส่ง `DATASET_DIR` กับ `REPLICONS_CSV` ให้ `gc_signal.py` ด้วย
เพราะสองตัวนี้เคยฮาร์ดโค้ดเป็น v1 และไม่มีอะไรส่งให้มัน

### `server/submit_all.sh`
**ทำอะไร** submit ทั้ง pipeline ของ v1 พร้อม dependency
**ทำงานยังไง** source env.sh แล้ว `sbatch` ด้วยค่า resource จาก env.sh **ทับ `#SBATCH`
ใน header ของแต่ละตัว** · รับ `all`/`tools`/`esm` · env `TOOLS` `TOOLS_MODE=serial`
`RUN_ZOU=1` `DRY_RUN=1`
**Slurm** ไม่ใช่ sbatch
**ต้องระวัง** **รันทั้งสาย v1 ไม่มีโหมด v2 ใช้กับ v2/v3 ไม่ได้** · เปิด `esm` ต้อง
export `ESM_CONFIG` ในเชลล์ก่อน · ถ้ายังไม่มี `manifest.csv` ขนาด array ใช้ 116 ·
ขนาด array ถูกจำกัดที่ `ARRAY_MAX` (default 500) เพราะ `MaxArraySize=1001` แล้วแต่ละ
task เดินหลาย shard — `PER_TASK` ที่พิมพ์ออกมาเป็นค่าที่ `foreach_shard` จะคำนวณได้เอง
จาก `SLURM_ARRAY_TASK_MAX` · `%throttle` มาจาก `TOOL_THROTTLE` (platon 3 · plasme 4 ·
plasmidhunter 2 · mobsuite 1) **ซึ่งรวมกันต้องไม่เกิน `MAX_PARALLEL`** เพราะ 40 CPU
เป็นเพดานต่อผู้ใช้ · ไม่ครอบคลุม 00–09, 19, 23
**แก้ล่าสุด** `53bd3bc` 2026-12-27 — จำกัดขนาด array และแบ่ง throttle รายเครื่องมือ

### `server/probe_server.sh` · `server/_fetch_gtdb_markers.sh` · `server/_smoke_core_gene.sh`
**ทำอะไร** `probe_server.sh` สำรวจคลัสเตอร์แบบอ่านอย่างเดียว (QoS, partition, glibc,
โควตา, ไดรเวอร์) · `_fetch_gtdb_markers.sh` สร้าง `gtdb_markers.hmm` (168 โมเดล
bac120 ∪ ar53 ของ GTDB r214) ที่ 08 ใช้ · `_smoke_core_gene.sh` ทดสอบกฎ core-gene
กับ 3 accession ที่รู้คำตอบแล้ว
**Slurm** ทั้งสามไม่ใช่ sbatch (login node; `_smoke_core_gene.sh` เรียก `srun` ภายใน)
**ต้องระวัง** `_fetch_gtdb_markers.sh` ต้องรันก่อน 08 · ข้ามถ้ามีไฟล์แล้ว ลบก่อนถ้าจะ
สร้างใหม่ · `_smoke_core_gene.sh` ต้องรัน 03 ก่อน และ**อ่านผลเอง** สคริปต์ไม่ตัดสินให้ ·
เคสทดสอบทั้งสามเป็น chromosome ทั้งหมด จึงทดสอบเส้นทาง plasmid→chromid ไม่ได้
**แก้ล่าสุด** `6a4fe03` 2026-10-26 · `19f3839` 2026-12-08 — แปลง marker ผ่าน hmmconvert
ก่อนต่อกัน · `c2eaf29` 2026-12-10 — activate env ก่อน python ตัวแรกของ smoke test

---

# `server/_*.py` — ตัวช่วยของสคริปต์ Slurm

### `server/_assembly_reports.py`
**ทำอะไร** โหลด `*_assembly_report.txt` ของทุก assembly ในพูล แล้วแปลงเป็น
`replicon_inventory.csv` ก่อนจะโหลดจีโนมจริงสักตัว
**ใครเรียก** `04_fetch_reports.sh` (`fetch`) · `05_ingest.sh` (`inventory`) ·
`_smoke_urls.py` import `https_url`/`parse_report` ไปใช้ต่อ
**ทำงานยังไง** `cmd_fetch` โหลดขนานด้วย ThreadPool (`--workers 8 --retries 3`) ·
`parse_report` เก็บเฉพาะ `Sequence-Role == assembled-molecule` แล้วแมป `plasmid`→plasmid,
`chromosome`/`linkage group`→chromosome, ที่เหลือ→`unknown`
**ต้องระวัง** `fetch` ข้ามไฟล์ที่มีแล้วและขนาดไม่เป็น 0 — report ที่ NCBI แก้ภายหลัง
จะไม่ถูกโหลดใหม่ · ต้องรันบน login node (compute node อาจไม่มีเน็ต) · `inventory`
ข้าม assembly ที่ไม่มี report โดยแค่นับเป็น `missing` ไม่ล้ม
**แก้ล่าสุด** `0ca2c69` 2026-12-07 — สร้างชุด v2 บนเซิร์ฟเวอร์

### `server/_audit_gates.py`
**ทำอะไร** ตรวจชุดข้อมูลที่สร้างเสร็จด้วย gate 9 ข้อ แต่ละข้อมาจากข้อบกพร่องที่วัดได้
ของชุด 500 assembly แล้วคืน exit code เท่าจำนวน gate ที่ไม่ผ่าน
**ใครเรียก** `09_cluster_build.sh`
**ทำงานยังไง** `load` อ่าน train/val/test.csv แล้วต่อกัน · `build_gates` คืน
`(ชื่อ, ผ่านไหม, ค่าที่วัดได้, ค่าที่ต้องการ)` · gate หลัก: assembly/replicon/cluster/
sha256 ไม่ข้าม split · genus TVD(train,test) < `--max-genus-tvd` (0.15) · ทิศ Cohen's d
ของ GC ตรงกับ train · test มี plasmid replicon ≥ `--min-test-plasmid-replicons` (300) ·
replicon เดียวไม่เกิน 5% ของ positive ใน test · positive ที่มี host chromosome ใน
split เดียวกัน ≥ 0.90 · positive rate ≥ 0.10
**ต้องระวัง** **`--replicons` ไม่มีผลกับ gate ข้อไหนเลย** — `reps` ถูกส่งเข้า
`build_gates` แล้วไม่ถูกใช้ในฟังก์ชัน · default `--dataset-dir` ชี้ v1 แต่ 09 ส่ง
`$DATASET_OUT_DIR` ที่อ่านจาก config ให้เสมอ ·
gate ถูกข้ามเงียบ ๆ ถ้า CSV ขาดคอลัมน์ จำนวน gate ที่รายงานจึงไม่คงที่ ·
**`--warn-only` บังคับ exit 0 ตลอด** อย่าเอา exit code ไปสรุปว่าผ่าน
**แก้ล่าสุด** `6a3d36a` 2026-12-09 — ตัดสินทิศ GC เทียบกับ train และหยุดให้ 09 อ้างว่า
ผ่านทั้งที่ยังไม่ได้ตรวจ

### `server/_core_gene_qc.py`
**ทำอะไร** นับ single-copy core gene (HMM ของ GTDB 168 ตัว) ต่อ replicon ด้วย Prodigal +
hmmsearch แล้วทำเครื่องหมายสองอย่าง: plasmid ที่มี core gene ≥ `--min-core-genes`
เป็น `chromid` และ assembly ที่ core gene ครบแต่กระจัดกระจายเป็น `shattered`
**ใครเรียก** `08_label_qc.sh` (โหมด shard และ `--merge`) · `_smoke_core_gene.sh`
**ทำงานยังไง** `cmd_shard` แบ่ง assembly ด้วย `i % n_shards == shard-1` →
Prodigal `-p meta` → `hmmsearch --cut_ga` → เขียน `<work>/<acc>.tbl` (ข้ามถ้ามีแล้ว
และไม่ว่าง, ลบ `.faa` หลังเสร็จ) · `cmd_merge` อ่านทุก `.tbl` นับ marker ที่ต่างกัน
ต่อ contig แล้วใส่คอลัมน์ `label_qc` · จากนั้น `groupby("assembly_accession")`
หา `sum` กับ `max` ของ `core_genes`: assembly ที่ `sum >= --min-assembly-core` (100)
แต่ `max < --min-primary-core` (50) ได้ `label_qc = "shattered"` ทับ chromid
**ต้องระวัง** ตัว `.py` **เขียนแค่คอลัมน์ `label_qc` ลง `replicons_label_qc.csv`
ไม่แตะ `replicon_type`** การเปลี่ยนจริงเกิดใน `08_label_qc.sh` โหมด MERGE ·
เปลี่ยนได้ทางเดียว plasmid→chromid ไม่มีทางย้อน · รัน MERGE ซ้ำจะพิมพ์ "เปลี่ยนป้าย 0"
ทั้งที่ผลยังอยู่ครบ เพราะ `replicon_type` ไม่ใช่ `plasmid` แล้ว · **กฎ shattered ต้องใช้
สองเกณฑ์คู่กันเสมอ** ถ้าดู `max` อย่างเดียวจะลบ endosymbiont ทิ้งทั้งหมด — Carsonella
0.16 Mb มี marker รวม 12 ตัว ต่ำกว่าทั้งสองเกณฑ์จึงรอด ส่วนจีโนมที่แตกมี marker ครบ
แต่กระจาย · ที่ v3 กฎนี้จับได้ 6 assembly / 138 replicon [วัด 2026-12-23] ·
`--work` ใช้ร่วมกัน
ทุกเวอร์ชัน resume ดูแค่ว่ามี `.tbl` ไม่ตรวจว่า FASTA เปลี่ยน และ `--merge` อ่านทุก
`.tbl` ในโฟลเดอร์ รวมของ assembly ที่ไม่อยู่ในรอบปัจจุบัน · เคสทดสอบ `KNOWN` ทั้งสาม
เป็น chromosome จึงไม่ได้ทดสอบเส้นทาง plasmid→chromid
**แก้ล่าสุด** `20ca632` 2026-12-23 — เพิ่มกฎ shattered (core ครบแต่กระจาย) พร้อม `--min-assembly-core` / `--min-primary-core`
`57e0223` 2026-12-10 — บันทึกว่าเคสที่รู้คำตอบสามเคสให้ผลอะไรจริง

### `server/_select_assemblies.py`
**ทำอะไร** เลือก assembly ที่จะใช้สร้างชุดข้อมูล หรือด้วย `--simulate` พิมพ์บันได
ของขนาดเป้าหมายต่าง ๆ โดยไม่เขียนไฟล์
**ใครเรียก** `06_select.sh`
**ทำงานยังไง** `load_pool` อ่าน `assemblies_filtered_all.csv` จาก `--pool-dir` ·
`attach_counts` merge กับ `replicon_inventory.csv` (inner join) ไม่มีก็ประมาณจาก
`replicon_count` × `FALLBACK_CALIBRATION` 0.715 · `filter_genus_both_classes`
(เมื่อส่ง `--require-genus-both-classes`) ทิ้ง genus ที่ผลรวม `n_plasmid` หรือ
`n_chromosome` เป็น 0 · `select` shuffle ด้วย seed → `head(max_per_species)`
ต่อ `species_taxid` → `head(max_per_genus)` ต่อ genus → `head(n)` ·
`describe` ทำนาย plasmid/chromosome, positive rate, CI, จำนวน fragment ·
เขียนผลลง `--meta-dir/assemblies.csv`
**ต้องระวัง** `--max-per-genus 0` = auto `max(30, n//25)` **โตตาม n** ·
การคลาย cap ให้ผลเป็น superset เพราะ shuffle คงที่และ `head(k)` ต่อกลุ่มเป็น monotone
แต่จะเป็น superset แท้ก็ต่อเมื่อตรึง `--max-per-genus` ไว้ · `attach_counts` ใช้
inner join assembly ที่ไม่มี report **หลุดจากพูลเงียบ ๆ** · `n_chromosome =
n_replicon - n_plasmid` ทำให้ molecule แบบ `unknown` ถูกนับเป็น chromosome ·
`PLASMID_FRAGS_AT_CAP8 = 4.48` วัดจากชุด 500 เดิม คำทำนาย fragment จึงเป็นค่า
ประมาณจากชุดนั้น · เขียนทับ `assemblies.csv` โดยไม่สำรอง ·
**`--require-genus-both-classes` ปิดโดย default** เพื่อให้ v1/v2 ยัง reproduce ได้
เปิดเมื่อ config มี `selection.require_genus_both_classes: true` · ตัวกรองนี้
**exit 1 ถ้าไม่มี `replicon_inventory.csv`** เพราะค่าประมาณจาก `replicon_count`
อาจทำให้ทิ้ง genus ผิดตัว · **`--pool-dir` คนละตัวกับ `--meta-dir`** ตัวแรกคือที่อ่าน
พูล (ของร่วมทุกเวอร์ชัน) ตัวหลังคือที่เขียน `assemblies.csv` (ของเวอร์ชันนั้น)
ไม่ส่ง `--pool-dir` = ใช้ `--meta-dir` ทั้งสองทาง ซึ่งคือพฤติกรรมเดิม
**แก้ล่าสุด** `a5dafbe` 2026-12-20 — ตาราง `--simulate` เพิ่มคอลัมน์ "ได้" (จำนวนจริง
หลัง cap) คู่กับ "ขอ" (`--target-n`) สองค่านี้ต่างกันได้มากและของเดิมโชว์แค่ "ขอ" ·
ก่อนหน้านั้น `3a4e1fa` — เพิ่มตัวกรอง genus §5.2 และ `--pool-dir` เพื่อให้ v3
อ่านพูลจาก `data/metadata` แต่เขียนลง `data/metadata_v3`

### `server/_sketch_prepass.py`
**ทำอะไร** คำนวณ MinHash sketch ของทุก replicon ที่ step05 จะ cluster ล่วงหน้า
เป็น shard ขนานกัน เขียนเป็น chunk `.npz` ทันทีที่เต็ม
**ใครเรียก** `08b_sketch.sh` · ฝั่งผู้ใช้ผลคือ `step05_cluster.py` ที่อ่าน chunk ต่อ
**ทำงานยังไง** เลือก replicon แบบเดียวกับ step05 (chromosome/plasmid และ
`length >= min_fragment_length`) · รวม id ที่มี sketch แล้วจากไฟล์เก่าและโฟลเดอร์ chunk ·
**แบ่ง shard ตามไฟล์ FASTA** ไม่ใช่ตาม replicon · เรียก `sketch()` ของ step05 ตัวเดียวกัน ·
`flush` เขียนแบบ atomic (`.tmp` แล้ว `os.replace`) — ต้องส่ง file handle ไม่ใช่ path
ไม่งั้น `np.savez_compressed` เติม `.npz` ให้เอง
**ต้องระวัง** เงื่อนไขเลือก replicon **เขียนซ้ำสองที่** (ที่นี่กับ step05) แก้ที่เดียว
step05 จะไป sketch เองเงียบ ๆ · อ่าน `replicons.csv` จึงควรรันหลัง 08 MERGE ·
resume ได้ระดับ chunk ถูกฆ่ากลางทางเสีย replicon ที่ค้างใน buffer ไม่เกิน `flush_every`-1 ·
รัน shard เดียวกันพร้อมกันสองงานจะเขียนชื่อไฟล์ชนกัน · หา `sequence_id` ใน FASTA ไม่เจอ
จะ exit 1 หลังเขียน chunk ที่ได้ไปแล้ว
**แก้ล่าสุด** `4152576` 2026-12-13 — ไฟล์ใหม่ ทดสอบแล้ว sketch ตรงบิตต่อบิตกับที่
step05 คำนวณเอง 6/6

### `server/_dataset_facts.py`
**ทำอะไร** พิมพ์จำนวน fragment/assembly/replicon/plasmid ของแต่ละ split แล้ว exit 1
ถ้าไม่ตรงกับตัวเลขที่ฮาร์ดโค้ดไว้
**ใครเรียก** `02_verify_data.sh`
**ทำงานยังไง** ตาราง `EXPECTED_BY_DATASET` คีย์ด้วยชื่อโฟลเดอร์ รู้จัก `dataset_mixed`
และ `dataset_v2` (train 25,196 / val 5,931 / test 5,607)
**ต้องระวัง** **`env.sh` ทำ `export DATASET_DIR=...dataset_mixed` โดยไม่มีเงื่อนไข**
ตั้งจากข้างนอกไม่ได้ จะตรวจ v2 ต้องรัน `python3 -I server/_dataset_facts.py` ตรง ๆ ·
ชื่อโฟลเดอร์ที่ไม่อยู่ในตารางจะ **exit 0 โดยไม่ assert อะไร** อย่านับว่าผ่าน
**แก้ล่าสุด** `8dbe4fe` 2026-12-12

### `server/_shard_plan.py`
**ทำอะไร** พิมพ์แผนงาน embedding เป็นบรรทัด `split shard n_shards cached|pending`
**ใครเรียก** `20_esm_embed.sh`
**ทำงานยังไง** โหลด config ด้วย `esm2.data.load_config` วนตาม `esm.shards` ต่อ split
แล้วถาม `data.is_cached`
**ต้องระวัง** default `--config` ชี้ v1 (ตั้งใจ) · **`load_config` สร้างโฟลเดอร์
`cache_dir` และ `results_dir` ให้ทันที** แค่ดูแผนก็สร้างโฟลเดอร์ขึ้นมา · ชื่อไฟล์ cache
อิงแค่ชื่อ split ไม่มี identity ของ dataset ชี้ `dataset_dir` ไป v2 แต่ปล่อย `cache_dir`
เป็น v1 จะรายงาน "cached" ผิด
**แก้ล่าสุด** `fa4fbbc` 2026-10-19

### `server/_regression_check.py`
**ทำอะไร** รัน config ของแล็ปท็อปซ้ำด้วย `train_eval.py` แล้วเทียบ MCC ต่อ variant
กับ `results_mixed/esm2_variants.csv` เพื่อยืนยันว่า refactor ไม่เปลี่ยนตัวเลข
**ใครเรียก** `22_esm_train.sh` (ข้ามด้วย `SKIP_REGRESSION=1`)
**ทำงานยังไง** เขียน `config_regression.yaml` โดยแทน `results_dir: "results_mixed"`
เป็น `"results_regression"` แล้วรัน `train_eval.py --device cpu` · tolerance ต่อ variant
= max(`--tolerance` 0.02, ช่วง min-max ของ MCC ข้าม seed)
**ต้องระวัง** **ผูกกับ v1 โดยตั้งใจ และไม่อ่าน `ESM_CONFIG`** แม้ 22 จะตั้งไว้ —
เป็นการเช็กโค้ด ไม่ใช่เช็กผลบน v2 · **สร้างไฟล์ `config_regression.yaml` ในโปรเจกต์
ทุกครั้ง** · การ replace เป็น string ตรงตัว ถ้า `config.yaml` เปลี่ยนรูปบรรทัดนั้น
การแทนจะไม่เกิดแล้ว `train_eval.py` **จะเขียนทับ `results_mixed`** ซึ่งห้ามทับ
**แก้ล่าสุด** `fa4fbbc` 2026-10-19

### `server/_timed_run.py` · `_cache_esm_weights.py` · `_check_ml_env.py` · `_smoke_urls.py`
**ทำอะไร** `_timed_run.py` ครอบคำสั่งแล้วเขียน wall/CPU/RSS/exit code ลง JSON ·
`_cache_esm_weights.py` โหลด checkpoint ESM-2 สองตัวลง `$HF_HOME` ·
`_check_ml_env.py` พิมพ์เวอร์ชัน torch/CUDA/numpy/pandas/sklearn/transformers ·
`_smoke_urls.py` หา URL ของ accession ที่ระบุ และสร้าง `replicons.csv` จิ๋วให้ smoke test
**ใครเรียก** ตามลำดับ: `lib.sh` (`timed_tool`) → 11/12/16/17 · `00_setup_envs.sh` ·
`00_setup_envs.sh` · `_smoke_core_gene.sh`
**ต้องระวัง** `_timed_run.py` ใช้ `ru_maxrss` ของ child ทุกตัวที่ reap ถูกต้องเมื่อมี
child ตัวเดียว หน่วย KiB · JSON ไม่ใช่ตัวตัดสินว่าสำเร็จ ตัวเรียกต้องเช็กไฟล์ผลเอง ·
`_check_ml_env.py` **ไม่มี assert** setup จึงไม่ล้มต่อให้ torch ผิดเวอร์ชัน ·
`_smoke_urls.py` สร้าง `replicons.csv` แค่ 6 คอลัมน์ **ห้ามเอาไปใช้เป็นของ pipeline**
**แก้ล่าสุด** `a016c17` 2026-11-02 · `fa4fbbc` 2026-10-19 · `fa4fbbc` 2026-10-19 ·
`5ed1f85` 2026-12-09 — สร้าง URL จากหัวคอลัมน์ ไม่ใช่ column 20

---

# `esm2-attention/` — โมเดลหลัก

## config

ทุก path ใน config resolve เทียบ**โฟลเดอร์ของไฟล์ config เอง** ไม่ใช่ cwd และ
`load_config` **สร้าง `cache_dir` กับ `results_dir` ให้ทันที** path ที่พิมพ์ผิดจึง
สร้างโฟลเดอร์ว่างโดยไม่มี error

| | `config.yaml` | `config_server.yaml` | `config_v2_server.yaml` | `config_v3_server.yaml` |
|---|---|---|---|---|
| ที่ไหน | แล็ปท็อป | CU-AIM | CU-AIM | CU-AIM |
| `dataset_dir` | `dataset_mixed` | `dataset_mixed` | `dataset_v2` | `dataset_v3` |
| `baseline_dir` | `../baseline/results` | `../baseline/results_mixed` | `../baseline/results_v2` | `../baseline/results_v3` |
| `cache_dir` | `cache_mixed` | `cache_server` | `cache_v2` | `cache_v3` |
| `results_dir` | `results_mixed` | `results_server` | `results_v2` | `results_v3` |
| compute | CPU, `max_orfs: 10`, `subsample`, 2 seed, 15 epoch | GPU bf16, `max_orfs: null` + hard cap 512, 5 seed, 60 epoch | เหมือน server | เหมือน server |

`config_server.yaml` ชี้ v1 **โดยตั้งใจ** เพราะ `results_server/` ถูกสร้างด้วยไฟล์นั้น
ส่วน `config_v2_server.yaml` ต่างจากมันแค่สี่ path เท่านั้น สิ่งที่ยังเป็นของ v1 ในไฟล์ v2:
คอมเมนต์ตัวเลข 112,929 / 8.79 M ORF / 2.8% · บรรทัด "Run with" ยังเขียน
`--config config_server.yaml` · `shards: 12/3/3` ตั้งไว้สำหรับ v1 ซึ่ง v2 มี fragment
น้อยกว่ามาก · `baseline_dir: ../baseline/results_v2` **ยังไม่มีอยู่จริง**

`config_v3_server.yaml` สร้าง 2026-12-23 ต่างจาก `config_v2_server.yaml` **แค่สี่ path
เท่านั้น** ยืนยันด้วย `yaml.safe_load` เทียบคีย์ต่อคีย์แล้วว่าไม่มีคีย์อื่นต่าง · หัวไฟล์เขียน
`--config config_v3_server.yaml` ถูกต้องแล้ว ไม่ใช่ของ v1 ที่ติดมา · `baseline_dir:
../baseline/results_v3` **ยังไม่มีอยู่จริง** เหมือนกัน · **`variants` เหลือสองตัว**
ตั้งแต่ 2026-12-26 (`esm2` กับ `esm2+gc+ori`) สองบรรทัดของ `esm2+gc`/`esm2+ori` ถูก
คอมเมนต์ไว้ในไฟล์ เอากลับมาได้โดยไม่ต้องเทรนของเดิมซ้ำเพราะ `results_v3/partial`
ถูกข้าม · ladder จึงเป็น 2 variant × 2 regime × 5 seed = 20 run ไม่ใช่ 40 ·
`esm.shards` ปรับเป็น
**40/10/10** เมื่อ 2026-12-25 หลัง job 442241 พิมพ์จำนวน fragment ออกมา (train 257,267 /
validation 60,660 / test 60,665 → 6,432 / 6,066 / 6,067 ต่อ shard ซึ่งเท่ากับ ~6.6k ของ v1
ที่วัดได้ ~10 นาทีและ ~310 MiB ต่อ shard) ทั้ง pass คาด ~9.9 ชม. [ถอด จาก 0.098 s/fragment
ที่วัดใน job 411706] ซึ่งเกินเพดาน gpu40g 8 ชม. จึงต้อง submit สองรอบ — ไม่เป็นไรเพราะ shard
ที่มีไฟล์แล้วถูกข้าม · **ถ้าจะเปลี่ยนเลขนี้อีกต้องล้าง `cache_v3/` ด้วย** เพราะ tag ของ shard
ไม่มีจำนวน shard รวม ผสมสอง layout แล้วไม่มี error

### `esm2-attention/esm2/data.py`
**ทำอะไร** โหลด config/ตาราง split, subsample แบบ stratified พร้อมน้ำหนัก, จัดการ
embedding cache (legacy `.npz` และ memmap `.npy`+`.meta.npz`)
**ทำงานยังไง** `load_config` resolve สี่ path · `stratified_subsample` ให้น้ำหนัก N/n
ต่อแถว · `embedding_paths` ตั้งชื่อ `emb_{split}[.shardNNNN].data.npy|meta.npz` ·
`EmbeddingSet` อ่านได้ทั้งสองฟอร์แมตและ memmap ตัว matrix
**ต้องระวัง** **ชื่อ cache สร้างจาก split + shard เท่านั้น ไม่มี dataset identity**
และ `is_cached` เช็กแค่ว่าไฟล์มีอยู่ · tag ของ shard ไม่มีจำนวน shard รวม
เปลี่ยน `--n-shards` โดยไม่ลบ cache จะปนกัน · `load_table` ต้องมีคอลัมน์ครบแปดตัว
**แก้ล่าสุด** `fa4fbbc` 2026-10-19

### `esm2-attention/esm2/composition.py`
**ทำอะไร** feature ระดับทั้ง fragment: block `gc` (4 มิติ) และ `ori` (8 มิติ, proxy ของ origin)
**ทำงานยังไง** `gc_features` GC รวม, std ราย chunk (20 chunk), min/max GC หน้าต่าง
200 bp · `ori_features` cumulative GC skew, GC/AT skew, หน้าต่าง AT สูงสุด,
ความหนาแน่น DnaA box (TTATCCACA สองสาย mismatch ≤1), สัดส่วน 12-mer ซ้ำ
**ต้องระวัง** **ไม่ได้หา origin จริง** แค่วัดองค์ประกอบ · `baseline/run_composition.py`
import ไฟล์นี้ตรง ๆ **แก้ที่นี่เปลี่ยนทั้ง ESM variant และ composition baseline** ·
`ori_features` สร้าง array (n-8)×9 ต่อ fragment ใหญ่ขึ้นตามความยาว (ถึง 100 kb)
**แก้ล่าสุด** `88e207e` 2026-10-14

### `esm2-attention/esm2/{embed,model,orfs,metrics}.py`
**ทำอะไร** `embed.py` ฝังเปปไทด์ด้วย ESM-2 แล้ว mean-pool เป็นหนึ่งเวกเตอร์ต่อ ORF ·
`model.py` attention pooling เหนือ ORF embedding แล้วเข้า MLP หัวเดียว ·
`orfs.py` แปลหกเฟรมแล้วตัดที่ stop codon เก็บเปปไทด์ที่ยาวที่สุด ·
`metrics.py` เมตริกถ่วงน้ำหนัก (plasmid = positive) ที่ re-weight กลับเป็นสัดส่วนจริง
**ต้องระวัง** `embed.py` tokenizer **ตัดที่ `max_length`=1024** ORF ที่ยาวกว่าถูกตัด
และ `amp` มีผลเฉพาะบน CUDA · `model.py` ถ้า `aux_dim>0` ต้องส่ง `aux` เสมอ
fragment ที่ไม่มี ORF เข้ามาเป็นเวกเตอร์ศูนย์ตัวเดียว · `orfs.py` เป็นช่วงระหว่าง
stop **ไม่ใช่ ORF ที่มี start codon** · `metrics.py` `BUCKET_ORDER` **ฮาร์ดโค้ด
6 bucket ของ v1** (bucket อื่นถูกต่อท้าย ไม่ตก) และ `replicon_metrics` ไม่ถ่วงน้ำหนัก
ถูกเมื่อไม่ได้ subsample · `roc_auc_score` error ถ้าชุดมีคลาสเดียว
**แก้ล่าสุด** `fa4fbbc` 2026-10-19 (embed/model/orfs) · `88e207e` 2026-10-14 (metrics)

### `esm2-attention/extract_features.py`
**ทำอะไร** ขั้นที่หนึ่ง: เรียก ORF, คำนวณ composition feature, ฝัง ESM-2 ทีละ shard แล้วเขียน cache
**ทำงานยังไง** `build_shard` ข้ามถ้า `is_cached` → subsample → ส่ง fragment ให้
worker pool ผ่าน `imap` เพื่อรักษาลำดับและตรวจลำดับ id → `embed_peptides` →
fragment ไร้ ORF ได้แถวศูนย์หนึ่งแถว → `save_embeddings_mmap`
**ต้องระวัง** default `--config` คือ `config.yaml` (v1 แล็ปท็อป) · ไม่ตรวจว่า cache เก่า
มาจาก dataset ไหน · อ่าน `{split}.fasta` ตามลำดับแถวใน CSV **FASTA กับ CSV ต้อง
เรียงตรงกัน** · เขียน `subsample_{split}.csv` เฉพาะ shard 0
**แก้ล่าสุด** `fa4fbbc` 2026-10-19

### `esm2-attention/merge_shards.py`
**ทำอะไร** รวม cache รายชาร์ดเป็น cache เดียวต่อ split
**ทำงานยังไง** เช็กว่า shard ครบ → ตรวจ hidden/dtype ตรงกัน → เขียน matrix ผ่าน
`open_memmap` → ยืนยันว่า `row_in_split` เพิ่มเข้มงวด → เปิดอ่านซ้ำเพื่อตรวจ →
**ลบไฟล์ shard ทั้งหมด** ยกเว้นใส่ `--keep-shards`
**ต้องระวัง** **ลบ shard เป็นค่าเริ่มต้น** · ถ้ามี merged cache อยู่แล้วจะ skip
ไม่ว่ามาจาก dataset ไหน · ข้าม split ที่ `n_shards==1` · default `--config` คือ v1
**แก้ล่าสุด** `fa4fbbc` 2026-10-19

### `esm2-attention/predict_split.py`
**ทำอะไร** ให้คะแนน split หนึ่งด้วย checkpoint ที่ `train_eval.py` เขียนไว้แล้ว
แล้วหยุด ไม่เทรนอะไรใหม่
**ทำงานยังไง** เปิด `train` (เพื่อ standardise aux ด้วยสถิติของ train เท่านั้น)
กับ split ที่ขอ → วนทุก variant × regime → โหลด `checkpoints/{regime}_{slug}_seed*.pt`
ทุก seed → `predict()` ที่ import มาจาก `train_eval` → เฉลี่ย → เขียน
`probs/{slug}_{regime}_ensemble_best_{split}.npy`
**ต้องระวัง** **ได้เฉพาะ tag `best` ไม่มี `final`** เพราะ `train_eval.py:316-323`
เซฟแค่ `best_state` อะไรที่จูนจากผลของสคริปต์นี้ต้องเอาไปใช้กับ
`*_ensemble_best_test.npy` เท่านั้น ห้ามเอาไปใช้กับ `final` เพราะคนละน้ำหนัก ·
**ไม่เขียนทับไฟล์เดิมถ้าไม่ใส่ `--overwrite`** ตั้งใจให้เป็นแบบนี้ เพราะการรัน
`train_eval.py` ใหม่จะทับ `*_test.npy` กับ `esm2_variants.csv` แล้วตัวเลขที่รายงาน
ไปแล้วจะขยับ · FATAL ถ้า `aux_dim` ใน checkpoint ไม่ตรงกับ config
**แก้ล่าสุด** 2026-12-30 — สร้างใหม่

### `esm2-attention/train_eval.py`
**ทำอะไร** ขั้นที่สอง: เทรน feature ladder (4 variant × regime) บน cache ที่ฝังแล้ว
แล้วประเมินแบบถ่วงน้ำหนัก, ราย length bucket, ราย replicon
**ทำงานยังไง** standardize aux ด้วยสถิติ train · pad + bucket ตามจำนวน ORF ·
`regime_rows` สำหรับ resample 1:1 · `pos_weight = n_neg/n_pos` จากข้อมูลจริง ·
AdamW + early stop บน val AUPRC ถ่วงน้ำหนัก · ทีละ seed (`random_seed+100*i`)
เก็บ checkpoint `final`/`best` และ ensemble · resume ผ่าน `results/partial/*.json`
**ต้องระวัง** default `--config` คือ v1 · fingerprint รวม `dataset_dir` และ `cache_dir`
กัน resume ข้าม dataset ได้ **แต่กันเฉพาะ partial result ไม่ใช่ cache ที่เปิด** ·
ถ้า val ไม่มีสองคลาส AUPRC เป็น NaN แล้ว `best_state` เป็น `None` ทำให้
`load_state_dict` ล้ม · เส้นทาง `batch_size==1` โหลดทุก fragment เข้าหน่วยความจำ
**แก้ล่าสุด** `35d432d` 2026-12-10 — ให้ job เทรนรอดจากกำแพงเวลาที่ยังไงก็ต้องเจอ

### `esm2-attention/{summarize,verify_components,capture_environment}.py`
**ทำอะไร** `summarize.py` ขั้นที่สาม ทำตาราง markdown เทียบ ESM ladder กับ baseline
บน fragment ชุดเดียวกัน · `verify_components.py` ตรวจ 6 ข้อว่า re-implement ตรงกับ
prototype ก่อนเทรน · `capture_environment.py` บันทึก environment ลง `results_dir/environment.json`
**ต้องระวัง** `summarize.py` default config ชี้ `../baseline/results` (ชุด 5 kb)
และ **ข้ามเงียบ ๆ ถ้าไม่เจอไฟล์** — ผลของ `run_zou_mixed.py` ใช้ชื่อคนละแบบ
แถว Zou จึงไม่ปรากฏในตาราง · `capture_environment.py` อ่าน `sys.argv[1]` หรือ
`ESM_CONFIG` หรือ `config.yaml` · ข้อมูลฮาร์ดแวร์/OS ใช้ PowerShell เท่านั้น
**บน Linux คืนค่าว่าง** · SHA256 ของทั้ง `dataset_dir` ใช้เวลานานกับ FASTA ขนาด GB
**แก้ล่าสุด** `fa4fbbc` 2026-10-19 · `fa4fbbc` 2026-10-19 · `8dbe4fe` 2026-12-12

---

# `baseline/` — baseline ที่ implement เองและเทรนบน split ของเรา

`baseline/config.yaml` ชี้ v1 ทั้งหมด (`dataset_mixed`, `cache_mixed`,
`results_mixed`) และยังเป็น **default ของทุกสคริปต์** · `baseline/config_v3.yaml`
ต่างจากมันสามคีย์พอดี (`dataset_v3` `cache_v3` `results_v3`) ยืนยันด้วย
`yaml.safe_load` เทียบคีย์ต่อคีย์ · **ไม่มี `config_v2.yaml`**

สามพาธนั้นต้องขยับพร้อมกันเสมอ: cache ของ `prepare_features.py` ตั้งชื่อจาก split
อย่างเดียว (`seq_{split}.u8`) ไม่มี identity ของ dataset ย้าย `dataset_dir` แต่ลืม
`cache_dir` = เทรนบน k-mer ของเวอร์ชันเก่าเงียบ ๆ · ลืม `results_dir` = **เขียนทับ
`results_mixed/`** ซึ่งเป็นผล v1 ที่ห้ามแตะ

`load_config` resolve ทั้งสามพาธเทียบ**โฟลเดอร์ของไฟล์ config เอง** และ `mkdir`
`cache_dir` กับ `results_dir` ให้ทันที — config ที่วางผิดที่จะสร้างโฟลเดอร์ว่าง
โดยไม่ error

### `baseline/baselines/{data,features,models,train,metrics}.py`
**ทำอะไร** `data.py` อ่าน config/ตาราง, stream FASTA, memmap ของ base code, minibatch ·
`features.py` k-mer, TF-IDF (PlasFlow), standardise (Zou) · `models.py` `PlasFlowDNN`
และ `ZouMLP` (256-256-128-128-32-10-1) · `train.py` ตัวช่วย seed/thread/predict ·
`metrics.py` เมตริก**ไม่ถ่วงน้ำหนัก** ใช้ร่วมกับ `tools-baseline/`
**ต้องระวัง** `encode_split` ต้องการทุก fragment ยาวเท่ากัน **ใช้กับ mixed-length ไม่ได้** ·
`count_kmers` คืน uint16 **มีโอกาสล้น** ถ้า fragment ยาวมากกับ k เล็ก (ใช้กับ 5 kb เท่านั้น)
ส่วน `count_kmers_one` ไม่ล้น · `build_features` ข้ามถ้า meta json ตรง **โดยไม่ตรวจ dataset** ·
`metrics.BUCKET_ORDER` ฮาร์ดโค้ด 6 bucket ของ v1 และ `tools-baseline/toolbase/cfg.py`
import ไฟล์นี้ตรง ๆ
**แก้ล่าสุด** `88e207e` 2026-10-14 · `e7d5e31` 2026-11-02 · `85acb60` 2026-09-24 ·
`85acb60` 2026-09-24 · `ffa2382` 2026-11-04

### `baseline/{prepare_features,run_plasflow,run_zou,run_plasclass}.py`
**ทำอะไร** เส้นทาง 5 kb: `prepare_features.py` encode FASTA และสร้างเมทริกซ์ k-mer ·
`run_plasflow.py` retrain PlasFlow (DNN k=5,6,7 บน TF-IDF แล้วเฉลี่ย) ·
`run_zou.py` retrain Zou (MLP 7 ชั้นบน 6-mer ที่ standardise แล้ว, ensemble 3) ·
`run_plasclass.py` retrain PlasClass (logistic regression บน k=3..7, 10,952 มิติ)
**ต้องระวัง** ทั้งสี่รับ `--config` แล้ว (default ยังเป็น `config.yaml` = v1) · `config.yaml`
ปัจจุบันตั้ง `fragment_length: null` และชี้ชุด mixed-length `encode_split` จึงจะ raise —
**เส้นทางนี้ใช้ได้เฉพาะชุด 5 kb** · สามตัวหลังต้องมีผลของ `prepare_features.py` ก่อน ·
`run_plasclass.py` มีแค่ regime balanced
**แก้ล่าสุด** ทั้งสี่ `d946a6d` 2026-12-23 — เพิ่ม `--config` เพื่อให้ retrain บน v3
ได้โดยไม่ต้องแก้ `config.yaml` ด้วยมือ

### `baseline/run_zou_mixed.py`
**ทำอะไร** retrain Zou บนชุด mixed-length ในหน่วยความจำ สองตัวแปร (`zou` ใช้ count ดิบ,
`zou_lengthnorm` ใช้ความถี่) × สอง regime
**ทำงานยังไง** `build_counts` นับ canonical 6-mer ต่อ fragment แล้ว cache เป็น
`cache_dir/zou_k6c_{split}.npy` · ฟิต scaler บนแถวที่เทรนจริง · ensemble 3 โมเดล ·
เขียน `zou_mixed.json/.csv` และ `proba_{variant}_{regime}_test.npy`
**ต้องระวัง** default ของ `--config` ยังเป็น v1 และ
`server/18_zou.sh` **ไม่ส่งให้** · cache ถูกใช้ซ้ำถ้า shape ตรงเท่านั้น **ไม่ตรวจ
identity ของ dataset** · รัน `--regimes/--variants` ย่อยจะ**เขียนทับ** `zou_mixed.json/.csv`
ด้วยผลของรอบนั้นอย่างเดียว
**แก้ล่าสุด** `ffa2382` 2026-11-04 — แยก "ไม่มีสัญญาณ" ออกจาก "threshold ผิดสำหรับ base rate นี้"

### `baseline/baselines/kmer_mixed.py` · `run_plasclass_mixed.py` · `run_plasflow_mixed.py`
**ทำอะไร** รุ่น mixed-length ของ PlasClass กับ PlasFlow พร้อม cache k-mer
ที่นับทีละ fragment
**ทำงานยังไง** `kmer_mixed.build_counts()` วนอ่าน FASTA ทีละ record แล้วนับด้วย
`features.count_kmers_one` เขียนลง memmap `kmix_{split}_k{K}{f|c}.u32`
**เรียงตาม CSV ไม่ permute** (ต่างจาก `prepare_features.py` ที่เก็บ train แบบ
สลับไว้แล้ว) การสลับไปอยู่ใน `CountStream` แทน · `.json` ถูกเขียน**ท้ายสุด** จึงใช้
เป็นเครื่องหมายว่า cache ใช้ได้ · `run_plasclass_mixed.py` ต่อความถี่ canonical
k=3–7 เป็น 10,952 คอลัมน์ → StandardScaler → LogisticRegression (lbfgs)
regime `balanced` อย่างเดียว · `run_plasflow_mixed.py` DNN สามตัว k=5,6,7
non-canonical ผ่าน TF-IDF แล้ว vote
**ต้องระวัง** **uint32 ไม่ใช่ uint16** — fragment 100 kb มี 3-mer เกิน 65,535 ตัวได้
ซึ่งที่ 5 kb เป็นไปไม่ได้ ถ้าใช้ uint16 มันจะ wrap เงียบ ๆ สคริปต์เช็ก overflow
ทุกแถว · `features._iter_blocks` ฮาร์ดโค้ด itemsize 2 ไบต์ **อ่านไฟล์พวกนี้ไม่ได้**
จึงมี `kmer_mixed.fit_tfidf` ที่ทำเลขเดียวกันบน uint32 และเซฟเป็น
`tfidf_mixed_k{K}.npy` คนละชื่อกับของ fixed-length ซึ่งฟิตจากตัวเลขคนละชุด ·
**`run_plasclass_mixed.py` เทรนโมเดลเดียวครอบทุกความยาว ซึ่งต่างจากไปป์ไลน์ที่
เผยแพร่** (PlasClass มีโมเดลต่อ length bin และ v3 กินสี่ bin) บันทึกไว้ใน JSON
ช่อง `length_bins: "pooled"` ห้ามเอาขึ้นตารางโดยบอกว่าเป็น PlasClass ตามต้นฉบับ ·
PlasFlow ไม่มีคู่ counts/lengthnorm แบบ `run_zou_mixed.py` เพราะ TF-IDF
L2-normalise ทุกแถวอยู่แล้ว ความยาวจึงหักออกไปเอง
**แก้ล่าสุด** (ยังไม่ commit) 2026-12-30 — สร้างใหม่สำหรับ task 8

### `baseline/{run_composition,summarize,verify_features,capture_environment}.py`
**ทำอะไร** `run_composition.py` logistic regression 5 แบบ (`gc_only` `ori_only`
`gc+ori` `kmer5` `kmer5+gc+ori`) บนทั้ง dataset โดยไม่ subsample ·
`summarize.py` แปลง JSON ของ PlasFlow/Zou/PlasClass เป็น `summary.md` ·
`verify_features.py` เทียบ k-mer counter กับ brute force และ TF-IDF/scaler กับ sklearn ·
`capture_environment.py` บันทึก environment
**ต้องระวัง** `run_composition.py` `summarize.py` `capture_environment.py` รับ
`--config` แล้ว (default ยังเป็น v1) ส่วน `verify_features.py` **ไม่รับและไม่ต้องรับ**
เพราะไม่อ่าน config เลย · `capture_environment.py` บันทึกชื่อกับ sha256 ของ config
ที่ใช้จริงลง `environment.json` จึงบอกได้ว่าผลชุดนั้นมาจาก config ตัวไหน ·
`run_composition.py` import
`esm2.composition` ผ่าน `sys.path` และ **ไม่บันทึก probability ของ validation**
จึง score ที่ threshold ปรับแล้วในระดับเทียบกับ ESM ไม่ได้ · ไม่มีสคริปต์ใน `server/`
เรียก `run_composition.py` · `summarize.py` ขึ้นต้นไฟล์ด้วย BOM
**แก้ล่าสุด** `d946a6d` 2026-12-23 (เพิ่ม `--config` สามตัว) · `verify_features.py`
ยังเป็น `85acb60` 2026-09-24

### `baseline/plasme_arch/make_ref_proteins.py`
**ทำอะไร** ดึง FASTA ของ plasmid replicon ใน train split มาแบ่ง chunk เพื่อรัน prodigal
และสร้างฐาน protein cluster ของ PLASMe (กันการรั่วจาก PLSDB)
**ใครเรียก** `server/23_plasme_pc.sh`
**ต้องระวัง** ไม่มี path ของ v1 ในโค้ด ทุกอย่างมาจาก argument · ใช้ **replicon เต็ม
ไม่ใช่ fragment** โดยตั้งใจ · exit 1 ถ้า id ใดไม่พบใน FASTA ต้นทาง
**แก้ล่าสุด** `cc201ce` 2026-12-12

---

# `tools-baseline/` — เครื่องมือสำเร็จรูปที่เทรนมาแล้ว

**สี่ config ตั้งแต่ 2026-12-30** — `config_v3_validation.yaml` (จูนเกณฑ์ลูกผสม
BLASTn + ESM-2 นอก test split) และ `config_v3_train.yaml` (สร้างฟีเจอร์
PlasmidHunter เพื่อเทรน GaussianNB ใหม่ — เป็น split ที่โมเดลเห็นตอนเทรน
**ห้ามเอาผลขึ้นตารางหลัก**)
**ต้องมีไฟล์แยก ห้ามสั่ง `--split validation` หรือ `--split train` กับ
`config_v3.yaml`** เพราะ
`shard_by_assembly.py` เขียน FASTA ลง `shard_dir` เดียวกันทุก split และก่อนเขียน
มันลบ `*.fasta` เดิมทั้งหมด การสั่งแบบนั้นจะลบ shard ของ test ทั้ง 5,470 ตัวทิ้งเงียบ ๆ
สี่คีย์ที่ขยับพร้อมกัน: `split` `shard_dir` `out_dir` `results_dir` ส่วน `dataset_dir`
ไม่ขยับเพราะเป็นชุดเดียวกัน · ส่งผ่าน `TOOLS_CONFIG=` ตอน submit

ฐานยังเป็นสอง config: `config.yaml` (v1 — `dataset_mixed`, `results_mixed`, `shards`, `out`)
และ `config_v3.yaml` (สร้าง 2026-12-25 — `dataset_v3`, `../baseline/results_v3`,
`shards_v3`, `out_v3`) ยืนยันด้วย `yaml.safe_load` แล้วว่าต่างกัน**แค่สี่คีย์นี้**
ทุกสคริปต์รับ `--config` และตั้งแต่ 2026-12-25 `server/10 13 14` **ส่งให้แล้ว** ผ่าน
`$TOOLS_CONFIG` (default v3) ส่วน `12_mobsuite.sh` อ่าน `min_length` จากไฟล์เดียวกัน
`11/16/17` ไม่ต้องใช้ config เพราะอ่าน shard จาก `$SHARD_DIR` ซึ่ง `resolve_tools_dirs`
บังคับให้ตรงกับ config อยู่แล้ว

### `tools-baseline/fit_plasmidhunter.py`
**ทำอะไร** เทรน Gaussian naive Bayes ของ PlasmidHunter ใหม่บน train split ของเรา
แล้วให้คะแนน validation/test
**ทำงานยังไง** `read_batches()` อ่าน `task_*/` ทุกก้อนที่มี `.done` แล้ว**ตรวจว่า
`processed.txt` ของทุกก้อนรวมกันครอบคลุม index พอดี ไม่ขาดไม่ซ้ำ** · `fit()`
นับว่ายีนไหนปรากฏใน
fragment ของคลาสไหนกี่ครั้ง → `theta = count / n_class` · `var = theta(1-theta) +
epsilon` · `score()` ไม่สร้างเมทริกซ์ แต่ใช้รูปปิด
`log P(x|c) = S_c + Σ_{j∈hits} -(1-2θ_cj)/(2v_cj)` โดย `S_c` คือ log-likelihood
ของ fragment ที่ไม่มี hit เลย · เขียน `proba_plasmidhunter_refit_<split>.npy`
เรียงตาม `fragment_index_<split>.csv` และ `plasmidhunter_refit.json`
**ต้องระวัง** **เทรนใหม่แค่สองในสามส่วน** — `feature_genes` กับ `theta_/var_`
ส่วน `database.dmnd` (3.9 M โปรตีนของผู้เขียน) **ยังเป็นของเขา** เหมือนที่ PLASMe
ยังใช้ PLSDB ตัวเลขทุกตัวต้องรายงานพร้อมเส้นแบ่งนี้ ไม่งั้นมันอ่านเป็น retrain
ทั้งท่อซึ่งไม่ใช่ · รูปปิดนี้ **ไม่ใช่การประมาณ** ตรวจกับ `sklearn.GaussianNB`
บนข้อมูลสังเคราะห์แล้ว ต่างกัน 2e-14 · เมทริกซ์ทึบจะเป็น 257,267 × 630,200 =
1.30 TB จึงสร้างไม่ได้ · ยีนที่ไม่เคยเห็นใน train ถูกตัด ซึ่ง**ตรงตามคำตอบ**
เพราะ θ กับ v เท่ากันทั้งสองคลาส เทอมมันหักกันในอัตราส่วน posterior ·
`epsilon = 1e-9 × max Var` ตาม sklearn ทำให้ยีนที่โผล่คลาสเดียวได้ variance
2.5e-10 และ delta มหาศาล **นี่คือพฤติกรรมของรุ่นที่เผยแพร่ ห้ามแก้** ไม่งั้นเทียบกันไม่ได้
**แก้ล่าสุด** (ยังไม่ commit) 2026-12-30 — สร้างใหม่สำหรับ task 5

### `tools-baseline/toolbase/{cfg,parse,rules}.py`
**ทำอะไร** `cfg.py` โหลด config และ import เมตริกจาก `baseline/` · `parse.py` อ่านผล
ของสี่เครื่องมือโดยจับคอลัมน์ผ่านชื่อที่ normalise แล้ว ไม่ใช่ตำแหน่ง ·
`rules.py` ถอดกฎตัดสินของ Platon (3 โหมด) และ PLASMe (3 โหมด) ให้คำนวณซ้ำออฟไลน์
จากการรันครั้งเดียว
**ต้องระวัง** `cfg.load_config` mkdir สามโฟลเดอร์ให้ทันที · `parse.py` ไฟล์ผลที่ว่าง
หรือไม่มี **คืน DataFrame ว่างโดยไม่ error** ผู้เรียกต้องแยก "ไม่รัน" ออกจาก "ไม่พบอะไร" เอง ·
PLASMe ต้องอ่านจาก `PLASMe_candidate.csv` ไม่ใช่ `_report.csv` · `rules.py` ค่าคงที่
ถอดจากเอกสาร Platon 1.7 และ PLASMe v1.1 **เวอร์ชันที่ติดตั้งต่างไปจะไม่ตรง** ·
NaN ของ RDS ถือเป็น chromosome
**แก้ล่าสุด** `fa4fbbc` 2026-10-19 · `4618f76` 2026-11-02 · `4618f76` 2026-11-02

### `tools-baseline/shard_by_assembly.py`
**ทำอะไร** แบ่ง split หนึ่งเป็น FASTA รายละ assembly พร้อม manifest และ index ของ fragment
**ใครเรียก** `server/10_shard.sh`
**ทำงานยังไง** อ่านตาราง split → ถ้า shard ไม่ครบจะลบ `*.fasta` ทั้งหมดแล้วเขียนใหม่ →
สตรีม `<split>.fasta` ครั้งเดียว เขียนลง handle ของ shard ที่ `handle_for()` จ่ายให้ →
`groupby` ครั้งเดียวสร้าง `manifest.csv` (แถวที่ i+1 = array task i)
**ต้องระวัง** default config ชี้ v1 · `shard_dir` เป็น `tools-baseline/shards`
**ไม่แยกตามเวอร์ชัน** รันกับชุดใหม่โดยไม่เปลี่ยน config **จะลบ shard ของ v1** ·
`handle_for()` เปิดไฟล์ได้พร้อมกันมากสุด `max_open = 64` แล้ว evict แบบ LRU เพราะ
soft nofile limit ของคลัสเตอร์คือ 1,024 (hard 4,096) แต่ v3 test มี 5,470 shard —
job 442993 ตายด้วย EMFILE ที่ shard ที่ 1,021 · การ evict ปลอดภัยเพราะ CSV เรียงเป็นกลุ่ม
ตาม assembly อยู่แล้ว (วัดบน v3 test: 5,470 ช่วงต่อ 5,470 accession ไม่มีตัวไหนย้อนกลับมา)
และ reopen ใช้ `"ab"` ไม่ใช่ `"wb"` จึงไม่ตัดของเดิมทิ้งถ้าลำดับเปลี่ยนไปในอนาคต ·
`len(handles)` ไม่ใช่จำนวน shard อีกต่อไป ต้องใช้ `shards_written`
**แก้ล่าสุด** `64acdd9` 2026-12-27 — แก้ EMFILE ที่ 5,470 shard และเลิกสแกนตาราง
ทั้งใบหนึ่งรอบต่อหนึ่ง shard ตอนสร้าง manifest

### `tools-baseline/collect_{platon,mobsuite,plasme,plasmidhunter}.py`
**ทำอะไร** รวมผลของเครื่องมือหนึ่งตัวทุก shard เป็นตารางระดับ fragment
**ใครเรียก** `server/14_collect_score.sh`
**ทำงานยังไง** โครงคล้ายกัน: อ่านผลรายชาร์ด → fatal ถ้า shard หาย (platon มี
`--allow-missing-shards`) → left-join กับ `fragment_index` → กำหนด `reported`
และ `pred_*` → เขียน `predictions_<tool>_{split}.csv` · plasme/plasmidhunter ใช้
`.done` เป็นสัญญาณว่า shard เสร็จ ส่วน platon/mobsuite ใช้การมีอยู่ของไฟล์ผล
**ต้องระวัง** ต้องมี `shards/` จาก 10 และผลจาก 11/12/16/17 ก่อน · mobsuite ทิ้ง contig
สั้นกว่า `--min_length` และ fragment สั้นสุดของชุดคือ 1,000 bp **อยู่ขอบพอดี** ·
plasme `SystemExit` ถ้าโหมด `balance` ที่คำนวณซ้ำไม่ตรงกับรายงานของ PLASMe เอง ·
**plasmidhunter สมมติว่า fragment id มี underscore พอดีหนึ่งตัว** รูปแบบ id เปลี่ยน
แล้วจะ FATAL
**แก้ล่าสุด** `fa4fbbc` 2026-10-19 · `fa4fbbc` 2026-10-19 · `4618f76` 2026-11-02 ·
`4618f76` 2026-11-02

### `tools-baseline/{score_tools,collect_runtime,make_smoke_fasta}.py` และ `verify_*_modes.py`
**ทำอะไร** `score_tools.py` ให้คะแนนสี่เครื่องมือด้วยเมตริกเดียวกับ baseline ที่ retrain
โดยรายงานทั้งสามนโยบายสำหรับ fragment ที่ไม่ได้จำแนก · `collect_runtime.py` รวมต้นทุน
การรันต่อ shard และต่อ Mbp · `make_smoke_fasta.py` สร้าง FASTA เล็กสำหรับ smoke test ·
`verify_platon_modes.py` / `verify_plasme_modes.py` ตรวจว่ากฎ offline ตรงกับผลจริง
**ต้องระวัง** `score_tools.py` เขียน **`tool_baselines.json/.csv` ลง
`baseline/results_mixed/` โดยไม่มี suffix เวอร์ชัน** รันกับชุดใหม่ = ทับผล v1 ·
threshold ที่รายงานเป็น **oracle ปรับบน test เอง** ไม่ใช่ operating point ที่เทียบได้ ·
`collect_runtime.py` แถวที่มาจาก log จะมี `wall_only=True` (ไม่มี CPU/RSS) และแถว Zou
ครอบคลุมทุก split/regime/variant ไม่ใช่ต้นทุนต่อ shard · `make_smoke_fasta.py`
เลือก fragment **สั้นที่สุด** จึงไม่เป็นตัวแทนของการแจกแจงความยาว
**แก้ล่าสุด** `ffa2382` 2026-11-04 · `a016c17` 2026-11-02 · `fa4fbbc` 2026-10-19 ·
`fa4fbbc` 2026-10-19 · `4618f76` 2026-11-02

---

# `analysis/` — สคริปต์ทำรายงาน

รันแยกหลัง step07 และหลังได้ผลโมเดล `run_pipeline.py` ไม่ได้เรียก

### `analysis/dataset_stats.py`
**ทำอะไร** คำนวณตารางสถิติชุดข้อมูลสำหรับหัวข้อ dataset ของรายงาน (class balance,
ความยาว, GC, โครงสร้าง replicon, taxonomy, ความสมบูรณ์ของ split)
**ใครเรียก** `server/30_report.sh` (ไม่ส่ง `--dataset` จึงใช้ default v1)
**ต้องระวัง** **`--out` default เป็น `analysis/results` ไม่มี suffix** รันด้วย
`--dataset .../dataset_v2` โดยไม่ส่ง `--out` **จะทับผลของ v1** · `leakage_ok` ตรวจ
เฉพาะ cluster_id และ replicon_id ส่วน assembly ที่ข้าม split แค่รายงาน ไม่ถือว่าผิด
ซึ่งเป็นความจริงของ v1 แต่ v2/v3 ตั้งใจให้เป็น 0
**แก้ล่าสุด** `aba11ed` 2026-11-02

### `analysis/gc_signal.py`
**ทำอะไร** วัดว่า recall ของ plasmid fragment ขึ้นกับความต่างของ GC ระหว่าง plasmid
กับโครโมโซมโฮสต์หรือไม่
**ต้องระวัง** **ห้าพาธต้องเป็นชุดเดียวกันเสมอ** — `DATASET_DIR` `REPLICONS_CSV`
`BASE_RESULTS` `ESM_RESULTS` `ESM_CACHE` ตอนนี้ override ได้ครบและ default เป็น v3
ทั้งหมด · ที่ต้องระวังคือ `fragment_id` เป็นเลขลำดับที่ใช้ซ้ำข้ามเวอร์ชัน การ merge
จึงจับคู่สำเร็จแม้ชี้คนละชุด **ไม่มี error** · `OUT` ไม่มี suffix จึงทับผลเดิม ·
โมเดลที่เหลือ <30 fragment ยังถูกข้าม แต่ถ้าถูกข้าม**ทุกตัว**ตอนนี้ `sys.exit`
พร้อมพิมพ์ห้าพาธออกมา ไม่ใช่เขียนไฟล์ว่างแล้วจบปกติเหมือนเดิม
**แก้ล่าสุด** `f7a3b4e` 2026-10-28 · `93ce29c` 2026-12-30 — เปิด env override
ให้ `DATASET`/`REPLICONS` ย้าย default ทุกตัวเป็น v3 และ fail ดังเมื่อไม่เหลือโมเดล

### `analysis/run_provenance.py` · `analysis/dump_tables.py`
**ทำอะไร** `run_provenance.py` สรุปว่ามีข้อมูลผ่านการรันกี่ record และใช้ทรัพยากร
คลัสเตอร์เท่าไร · `dump_tables.py` พิมพ์ผลทุกไฟล์เป็นตาราง markdown ให้วางลงรายงาน
(อ่านอย่างเดียว ไม่เขียนไฟล์)
**ต้องระวัง** `run_provenance.py` default `ESM_CACHE`/`ESM_RESULTS` เป็น `*_server`
**ตรงข้ามกับ `gc_signal.py` และ `dump_tables.py` ที่ default เป็น `*_mixed`** ·
`DISK_TARGETS` ฮาร์ดโค้ดเป็น `data/dataset` (ชุด 5 kb) ตารางขนาดดิสก์จึงไม่ใช่ของ
v1/v2 แม้ตั้ง env แล้ว · จำนวน amino acid เป็นค่าประมาณ ·
`dump_tables.py` **ฮาร์ดโค้ด `_mixed` ในหลาย path** และ **ข้อความอธิบายใต้ตาราง
มีตัวเลขของ v1 ฝังอยู่** ("16,944 test fragments", "1 plasmid in 40",
"173 of the 381 plasmid replicons", "40:1") ใช้พิมพ์ผลของชุดอื่นแล้ว **ตัวเลขเหล่านี้
จะผิดโดยที่ตารางด้านบนถูก**
· `dump_tables.py` เคย**ล้มทั้งรายงาน**เมื่อ `gc_signal_recall_by_gap.csv` ว่าง
(pandas โยน `EmptyDataError` ไม่ได้คืน frame ว่าง) ตอนนี้ดักแล้วพิมพ์หมายเหตุแทน
**แก้ล่าสุด** `aba11ed` 2026-11-02 · `48fc267` 2026-11-04 · `93ce29c` 2026-12-30 —
ดัก CSV ว่างใน `dump_tables.py` · `6244c31` 2026-12-30 — เพิ่มสามหัวข้อ
(`plasclass_mixed_*` `plasflow_mixed_*` `plasmidhunter_refit`) ซึ่งอ่านจาก JSON
ไม่ใช่ CSV เพราะ `19b_mixed_baselines.sh` กับ `fit_plasmidhunter.py` เขียน JSON อย่างเดียว

### `analysis/hybrid_blastn_esm.py`
**ทำอะไร** จูนเกณฑ์ (identity, coverage) ของไปป์ไลน์ลูกผสม BLASTn-ทางลัด +
ESM-2-ตัวรับ บน validation แล้วเอาไปใช้กับ test ครั้งเดียว
**ทำงานยังไง** `load_split()` เปิด embedding cache ของ split เอา `fragment_id`
`label` `replicon_id` แล้ว **join กับ `predictions_blastn_<split>.csv` ด้วย
fragment_id ไม่ใช่ลำดับแถว** เพราะ cache เรียงตามตารางชุดข้อมูล ส่วน
`fragment_index_<split>.csv` เรียงตาม assembly · `hybrid_score()` คืน `1.0`
ถ้าผ่านประตู BLASTn ไม่งั้นคืนความน่าจะเป็นของ ESM-2 · `hybrid2_score()` ใช้
**สอง threshold** คนละค่าสำหรับกลุ่มที่ BLASTn ติดกับไม่ติด เพราะ positive rate
ต่างกัน 32.8% กับ 7.2% threshold เดียวจึงถูกไม่ได้ทั้งคู่ · `tune_two_thresholds()`
ค้นหา **ครบทั้งกริด ไม่ใช่ greedy** — เมื่อประตูคงที่ สองกลุ่มไม่ทับกัน TP/FP
จึงบวกกันได้ การเรียงคะแนนล่วงหน้าทำให้ทุกคู่ `(t_aligned, t_unaligned)` เป็น
lookup O(1) กริด 31 × 19 × 201 × 201 จึงรันได้ · ไล่กริด identity
0.70–1.00 ทีละ 0.01 × coverage 0.05–0.95 ทีละ 0.05 เลือกด้วย MCC ที่ threshold
0.5 **บน validation เท่านั้น** · เขียน `hybrid_blastn_esm.json`
**ต้องระวัง** อ่าน `<slug>_<regime>_ensemble_best_<split>.npy` **เท่านั้น** เพราะ
`predict_split.py` สร้างได้แค่ ensemble ของ `best_state` เอาเกณฑ์ที่จูนตรงนี้ไปใช้
กับไฟล์ `final` คือการเทียบ threshold ข้ามน้ำหนักคนละชุด และ **ตรวจจับจากไฟล์ผล
ไม่ได้** ต้องอ่านบรรทัดแรกที่สคริปต์พิมพ์ชื่อไฟล์ออกมา · รายงาน
`esm2_alone@val_tuned` คู่ไว้เสมอ เพราะลูกผสมที่แค่ขยับจุดทำงานจะชนะ
`esm2_alone@0.5` โดยไม่มีข้อมูลจาก BLASTn เลย · แยกผลเป็นกลุ่ม `aligned` /
`not_aligned` ด้วย ซึ่ง **positive rate ต่างกัน เทียบ MCC ข้ามกลุ่มไม่ได้**
เทียบได้แค่โมเดลต่อโมเดลภายในกลุ่มเดียวกัน
**แก้ล่าสุด** `38cff85` 2026-12-30 — สร้างใหม่สำหรับ task 1 · เพิ่มการแยกกลุ่ม

### `analysis/stack_esm_plasmidhunter.py`
**ทำอะไร** ตรวจว่าการเอา ESM-2 มาซ้อนกับ PlasmidHunter ที่เทรนใหม่ คุ้มมั้ย โดยใช้
array ความน่าจะเป็นที่มีอยู่แล้วทั้งบน validation และ test ไม่ต้องรันโมเดลใหม่เลย
**ทำงานยังไง** `load()` อ่าน `dataset_v3/<split>.csv` เอา `fragment_id` มาคู่กับ
`proba_plasmidhunter_refit_<split>.npy` (เรียงตามตารางชุดข้อมูล) และอ่าน cache
เอา `fragment_id` มาคู่กับ `esm2_gc_ori_balanced_ensemble_best_<split>.npy`
(เรียงตาม cache) แล้ว merge ด้วย fragment_id · นับว่าความผิดพลาดซ้อนทับกันแค่ไหน ·
ซ้อนสามแบบ — เฉลี่ยเฉย ๆ / logreg บนความน่าจะเป็น / logreg บน logit —
**fit บน validation แล้วยิง test ครั้งเดียว** · พิมพ์อย่างเดียว ไม่เขียนไฟล์
**ต้องระวัง** **array สองชุดเรียงคนละแบบ** และไม่มีตัวไหนพก id มาด้วย ถ้าจับคู่ผิด
จะไม่ error — `assert` ที่เทียบ label หลัง merge คือด่านเดียวที่จับได้ ·
ความน่าจะเป็นของ PlasmidHunter อิ่มตัวที่ 0/1 (GaussianNB 1.3 ล้านฟีเจอร์)
threshold ที่จูนได้จึงไปจบที่ 1.000 และ AUPRC ต่ำ (0.6541) ทั้งที่ MCC สูง
อย่าเอา AUPRC ของมันไปเทียบกับตัวอื่นตรง ๆ · `logreg บน logit` ให้ coef ของ
PlasmidHunter แค่ 0.089 เพราะ logit มันใหญ่มาก ไม่ได้แปลว่ามันไม่สำคัญ
**แก้ล่าสุด** `282dda5` 2026-12-31 — สร้างใหม่

### `analysis/replicon_vs_fragment.py`
**ทำอะไร** หาสาเหตุว่าทำไมการจัดอันดับระดับ fragment กับระดับ replicon บน v3 test
ถึงสลับกัน โดยเทียบ PLASMe `balance` กับ ESM-2+gc+ori แล้วแยกสามสาเหตุที่เป็นไปได้
ออกจากกัน
**ทำงานยังไง** `load()` เปิด embedding cache ของ split เอา `fragment_id` `label`
`replicon_id` + โหลด `$ESM_ARRAY` แล้ว **join กับ `predictions_plasme_<split>.csv`
ด้วย fragment_id ไม่ใช่ลำดับแถว** · เติม 0 ให้ fragment ที่ PLASMe ไม่รายงาน
(นโยบาย `chromosome` ตรงกับแถวพาดหัว) · รวมเป็น replicon สามแบบ — `plasme_mean`
(label แข็ง จึงเท่ากับโหวตข้างมาก) `esm_mean` (เฉลี่ยความน่าจะเป็นจริง)
`esm_vote` (ESM-2 ภายใต้กติกาเดียวกับ PLASMe) — เพื่อตีราคากติกาการรวมแยกจาก
threshold (`best_threshold()`) แยกจากข้อมูล (AUPRC/AUROC ระดับ replicon) ·
ส่วนสุดท้ายนับพลาสมิด ≥3 ชิ้นที่ถูกเรียกผิด **ทั้งเส้น** ซึ่งเป็นลายเซ็นของ
ความผิดพลาดที่สหสัมพันธ์กันภายใน replicon · พิมพ์อย่างเดียว ไม่เขียนไฟล์
**ต้องระวัง** `BASE_RESULTS` `ESM_RESULTS` `ESM_CACHE` default เป็น v3 ทั้งหมดและ
**ต้องขยับพร้อมกัน** เหมือน `gc_signal.py` · `ESM_ARRAY` default เป็น
`esm2_gc_ori_balanced_ensemble_best_test.npy` ซึ่งได้ fragment MCC 0.6783 /
replicon 0.9335 **ไม่ใช่** แถวพาดหัวในรายงานที่เป็น regime `full` (0.6817 /
0.9347) ถ้าจะอ้างตัวเลขให้ตรงรายงานต้อง override · `mcc@oracle` จูนบน split
เดียวกับที่รายงาน เป็นเพดาน ไม่ใช่จุดทำงาน · ไม่รองรับ split ที่ยังไม่มี
`predictions_plasme_<split>.csv` ซึ่งตอนนี้มีแค่ test
**แก้ล่าสุด** `2a54d14` 2026-12-30 — สร้างใหม่เพื่อตอบคำถามที่ค้างใน WORKLOG
ว่าทำไมสองระดับให้อันดับตรงข้ามกัน
