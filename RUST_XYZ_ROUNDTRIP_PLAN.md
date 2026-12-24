# XYZ 往復 (SMILES → 3D → XYZ → 結合予測 → SMILES) 大規模検証の進め方

PubChem の大規模標本で往復一致率を測り、100% を目指して直すための手順。
この文書だけ読めば始められるように書いてある。

関連文書: [README.md](README.md) (使い方)、[RUST_3D_PLAN.md](RUST_3D_PLAN.md) (3D 生成)。

## 1. 現状

ブランチ `claude/inspiring-cerf-eqde96`。

| ファイル | 役割 |
|---|---|
| `molrs/src/perceive.rs` | 座標だけから結合・次数・電荷・立体を予測する |
| `molrs/src/roundtrip.rs` | 往復と照合 (`Exact` / `Resonance` / `Stereo` / `Constitution`) |
| `molrs/src/xyz.rs` | XYZ の読み書き |
| `molrs/src/conformer/` | 3D 生成 |
| `molrs/examples/xyz_roundtrip.rs` | 一致率の測定ツール |
| `molrs/tests/xyz_roundtrip_gate.rs` | 1,000 件の全数一致ゲート |

リポジトリ内の PubChem 由来標本 (重複除去後 31,560 件) での結果:

| 測定 | 一致 |
|---|---|
| 既定の設定 | 31,553 (99.978%)。`Exact` 31,490、`Resonance` 63 |
| 別シード (`--seed 7`、2,000 件) | 1,999 |
| 全電荷を隠す (`--no-charge`、2,000 件) | 1,979 |

この標本の多くは調整にも使った。調整に使っていない 4,600 件では 99.93% だったが、
これは最後の調整より前の値。**大規模標本での未調整の一致率はまだ測っていない。**

残る 7 件 (CID):

| CID | 原因 |
|---|---|
| 6914515, 159256037, 177045491 | 孤立した金属などの酸化数。座標からは決まらない |
| 88000624, 11987155 | 形が同じ 2 つの Cp 環のどちらが負電荷を持つか。座標からは決まらない |
| 5747736, 99935569 | 立体表記のひずみが大きく、まともな 3D 構造を作れない |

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
grep -v '^Resonance' regress.out | cut -f1,2    # §1 の 7 件より増えていないこと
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
| (未測定) | | | | | | | |
