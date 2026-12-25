# XYZ 往復 (SMILES → 3D → XYZ → 結合予測 → SMILES) 大規模検証の進め方

PubChem の大規模標本で往復一致率を測り、100% を目指して直すための手順。
この文書だけ読めば始められるように書いてある。

関連文書: [README.md](README.md) (使い方)、[RUST_3D_PLAN.md](RUST_3D_PLAN.md) (3D 生成)。

## 1. 現状

ブランチ `claude/inspiring-cerf-eqde96`。

| ファイル | 役割 |
|---|---|
| `molrs/src/perceive.rs` | 座標だけから結合・次数・電荷・立体を予測する |
| `molrs/src/charge_counts.rs` | 孤立原子と金属の電荷が PubChem に現れる回数 (電荷の事前分布) |
| `molrs/src/roundtrip.rs` | 往復と照合 (`Exact` / `Resonance` / `Stereo` / `Constitution`) |
| `molrs/src/xyz.rs` | XYZ の読み書き |
| `molrs/src/conformer/` | 3D 生成 |
| `molrs/examples/xyz_roundtrip.rs` | 一致率の測定ツール |
| `molrs/tests/xyz_roundtrip_gate.rs` | 1,000 件の全数一致ゲート |
| `molrs/tests/xyz_external_geometry.rs` | molrs 以外 (GFN2-xTB) の座標での確認 |

**未調整の一致率は 99.947%** (調整に使っていない PubChem 無作為標本 10 万件、§4)。

リポジトリ内の PubChem 由来標本 (重複除去後 31,560 件、調整に使用) では 31,556 (99.987%)。
`Exact` 31,493、`Resonance` 63。

条件を変えた測定 (§4 の標本 A の先頭 5,000 件、調整に使用):

| 測定 | 一致 |
|---|---|
| 別シード (`--seed 7`) | 4,996 |
| 全電荷を隠す (`--no-charge`) | 4,967 |

リポジトリ内の標本で残る 4 件 (CID):

| CID | 原因 |
|---|---|
| 88000624, 11987155 | 形が同じ 2 つの Cp 環のどちらが負電荷を持つか。座標からは決まらない |
| 5747736, 99935569 | 立体表記のひずみが大きく、まともな 3D 構造を作れない |

標本 B に残る 53 件の内訳:

| 件数 | 種類 |
|---|---|
| 28 | 骨格は全て合い、離れた成分の間の電荷の配分だけが違う (23 件は孤立した金属を含む)。座標からは決まらず、PubChem の書き方の頻度で推測している |
| 12 | 骨格も成分ごとの電荷も合うが、不対電子の数 (ラジカルか両性イオンか) か立体が違う |
| 8 | 骨格の結合が違う。ひずんだかご型の分子が多い |
| 5 | 全電荷を満たす結合の割当てが無い (`PerceiveError`)。原因は未調査 |

標本 A に残ったかご型・橋かけ分子を 8 件調べたところ、6 件は RDKit でも 3D を作れなかった。

往復の一致率は molrs 自身が作った座標での値で、molrs の力場に固有の結合長の癖に
助けられうる。外部の座標での値は §5。

## 2. 守ること

- 照合の基準 (`roundtrip.rs` の `compare`) を緩めて一致率を上げない。
- 難しい分子を標本から除いて一致率を上げない。
- `Exact` と `Resonance` は分けて報告する。
- 未調整の値と、調整に使った標本での値を混ぜない。
- PubChem のデータは読み取りのみ。標本や結果のファイルはコミットしない。
- 作業は専用の worktree で行い、他のチェックアウトの未コミットの変更に触れない。
- push はこのブランチだけ。PR は作らない。

## 3. 手順

### 3.1 準備

```bash
git fetch origin
git worktree add ../molrs.worktree/xyz-roundtrip claude/inspiring-cerf-eqde96
cd ../molrs.worktree/xyz-roundtrip
cargo build --release -p molrs --example xyz_roundtrip

export REPO=$PWD
export PUBCHEM_DIR=...   # PubChem のデータがある場所
export WORK=...          # 標本と結果を置く、リポジトリ外の空のディレクトリ
ls -lh "$PUBCHEM_DIR"
```

以下は `CID-SMILES.gz` (1 行に CID、タブ、SMILES) がある前提。SDF など別の形式なら、
先に「CID、タブ、SMILES」へ変換する。

### 3.2 標本の抽出

既存の標本を除き、互いに重複しない 10 万件を 2 組取る。

```bash
cd "$WORK"
{
  zcat "$REPO"/corpus/struct2name_pubchem.tsv.gz | cut -f1
  zcat "$REPO"/corpus/name2struct_pubchem.tsv.gz | grep -v '^#' | cut -f2
  zcat "$REPO"/corpus/pubchem_inchi.jsonl.gz | sed -E 's/^\{"cid": "([0-9]+)".*/\1/'
} | sort -u > used.cid
zcat "$PUBCHEM_DIR/CID-SMILES.gz" \
  | awk -F'\t' 'NR==FNR {used[$1]; next} !($1 in used)' used.cid - \
  | shuf -n 200000 > pool.tsv
head -n 100000 pool.tsv > sample_a.tsv
tail -n +100001 pool.tsv > sample_b.tsv
```

`shuf` は毎回違う標本を返すので、`pool.tsv` を消さずに残す。

### 3.3 未調整の一致率を測る

**コードを変える前に**測る。4 コアで約 100 件/秒 (10 万件で約 17 分)。全コアを使う。

```bash
nice "$REPO"/target/release/examples/xyz_roundtrip < sample_a.tsv > a.out 2> a.log
tail -1 a.log                 # 集計
cut -f1 a.out | sort | uniq -c
grep -v '^Resonance' a.out    # 直す対象。「判定、CID、元の SMILES、予測」の順
grep '^slow' a.log            # 5 秒を超えた分子
```

この値を §4 の表に記録し、測ったコミットも書く。

### 3.4 分類して直す

不一致を原因ごとに分け、件数の多いものから直す。

1. 座標がおかしい (結合が伸びる、重なる) → `conformer/`
2. 接続の誤り → `perceive.rs` の `connect`
3. 次数・電荷の誤り → `perceive.rs` の `states` (コスト表)
4. 立体の誤り → `stereo.rs` / `perceive.rs` の立体部分
5. 座標から決まらない (§1 の種類) → 直さず、件数と理由を記録する

1 分子の XYZ は `xyz_roundtrip --xyz 'SMILES'` で見られる。

コスト表の値は互いに影響し、1 つ変えると別の分子が壊れやすい。例えば 5 員環の N⁻ を
一律に高くすると、フラザンは直るがポルフィリン Co 錯体が壊れた。変更のたびに確かめる:

```bash
{
  zcat "$REPO"/corpus/struct2name_pubchem.tsv.gz
  zcat "$REPO"/corpus/name2struct_pubchem.tsv.gz | grep -v '^#' | cut -f2,4
  zcat "$REPO"/corpus/pubchem_inchi.jsonl.gz \
    | python3 -c 'import sys, json
for l in sys.stdin:
    r = json.loads(l); print(r["cid"], r["s"], sep="\t")'
} | sort -u -t "$(printf '\t')" -k1,1 > regress.tsv
nice "$REPO"/target/release/examples/xyz_roundtrip < regress.tsv > regress.out
grep -v '^Resonance' regress.out | cut -f1,2    # §1 の 4 件より増えていないこと
```

### 3.5 別の標本で確かめる

直し終えたらコードを固定し、`sample_b.tsv` で測る。この値が直した後の未調整の一致率。
続けて直すなら `sample_b` も調整用になるので、次は新しい標本を取り直す。
余裕があれば 100 万件 (4 コアで約 3 時間) に広げる。

### 3.6 仕上げ

```bash
cd "$REPO"
cargo test --release
cargo clippy --all-targets    # 触ったファイルに警告が無いこと
git push origin claude/inspiring-cerf-eqde96
```

直した種類ごとに代表の分子を `molrs/tests/xyz_roundtrip_gate.rs` に足し、§1 と §4 を更新する。

## 4. 大規模標本の記録

| 日付 | コミット | 標本 | 件数 | Exact | Resonance | 不一致 | 調整に使ったか |
|---|---|---|---|---|---|---|---|
| 2026-12-25 | `fd3e2e5` | A | 100,000 | 99,619 | 256 | 125 | いいえ |
| 2026-12-25 | `013a175` | A | 100,000 | 99,672 | 262 | 66 | はい |
| 2026-12-25 | `fd3e2e5` | B | 100,000 | 99,647 | 264 | 89 | いいえ |
| 2026-12-25 | `013a175` | B | 100,000 | 99,682 | 265 | 53 | いいえ |
| 2026-12-25 | `f6cc758` | D の先頭 | 100,000 | 99,676 | 262 | 62 | いいえ |
| 2026-12-25 | `9d84439` | D の先頭 | 100,000 | 99,654 | 282 | 64 | いいえ |

標本 A・B は `CID-SMILES` (2024 年 4 月版) から §3.2 の手順で取った。標本 B の不一致は
中身を見たので、続けて直すときは新しい標本を取り直すこと。

`charge_counts.rs` は同じ `CID-SMILES` から A・B とリポジトリ内の標本を**除いて**数えた。
新しく取る標本はこの集計に含まれている (1 分子の寄与はごくわずかだが、厳密に分けるなら
その標本も除いて数え直す)。

`9d84439` で増えた不一致 2 件 (CID 137221879, 87349405) は、孤立した Na・Zr を伴う
スルホン酸で、電荷がスルホン酸側へ誤って配分される。`Exact` から `Resonance` へ移った 20 件は、
オキソ基を長さで単・二重に分けるのをやめた影響とみられる (個別には未確認)。
リポジトリ内の標本 31,560 件では `Exact` 31,474、`Resonance` 82、不一致 4 (件数は変わらず)。

## 5. 外部の座標での記録

molrs の力場は S–O⁻ を 1.68 Å、S=O を 1.50 Å に作るが、実際のスルホン酸イオンの S–O は
どれも約 1.45 Å でそろう。このため往復の測定では、非局在化したオキソ基
(スルホン酸、リン酸、過塩素酸など) を読めない弱点が見えなかった。

標本 D (`CID-SMILES` から新しく取り、修正には使っていない) を molrs 以外で 3D にして読ませた。
一致は、立体を除いた InChI (RDKit で計算) が元の SMILES と同じこと。全電荷は molrs と RDKit に与え、
入力欄の無い OpenBabel には与えていない。3D を作れなかった分子は分母に入らない。

| 標本 | 件数 | 修正前 `f6cc758` | 修正後 `9d84439` | 修正後・電荷なし | RDKit | OpenBabel |
|---|---|---|---|---|---|---|
| 無作為、RDKit の座標 | 9,815 | 99.39% | 99.61% | 98.89% | 94.28% | 91.68% |
| オキソアニオンを含む、RDKit の座標 | 1,314 | 23.97% | 95.36% | 89.57% | 52.51% | 7.31% |
| 同上、重原子 28 個以下、GFN2-xTB の座標 | 325 | 33.23% | 94.46% | 91.69% | 88.92% | 23.69% |

修正で新しく誤るようになったのは 2 分子 (CID 60103407, 129763567)。

- 残る不一致には、`[S+](=O)[O-]` と書かれたスルホンアミドのように、電子数や原子価の書き方が
  普通と違う元データが多い。
- RDKit の座標には H が N から約 1.34 Å 離れたものがあり、`[H+]` と読まれる。
- 実験構造、H の無い構造、金属錯体だけの標本では測っていない。
