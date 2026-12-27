# molrs

Rust ケモインフォマティクスライブラリ。SMILES パース・分子グラフ・芳香族認識・
SSSR・CIP 立体化学・正準化・SMARTS サブセット・3D 配座生成 (距離幾何 + UFF +
ETKDGv2 実験トーション) を依存クレートなしで提供する `molrs` クレートと、
その上の IUPAC 2013 命名エンジン `smiles2iupac` クレート (移植中) からなる。

もとは [smiles2iupac](../smiles2iupac) (Python) リポジトリ内 `rust/` で開発され、
独立したもの。Python 実装 (参照コミット a01eccd) をオラクルとした差分テストで
検証している — フィクスチャは `corpus/` にあり、採取・codegen ツール
(RDKit/Python が必要) は smiles2iupac リポジトリの `tools/` にある。

- 開発サイクル・規約: [RUST_PORT_HANDOFF.md](RUST_PORT_HANDOFF.md)
- 汎用化ロードマップ: [RDKIT_RUST_PLAN.md](RDKIT_RUST_PLAN.md)
- 3D 配座生成 (完了): [RUST_3D_PLAN.md](RUST_3D_PLAN.md)

- `name2struct`: IUPAC 名 → 構造。
- `struct2name`: 構造 (SMILES) → IUPAC 名。作った名前は必ず `name2struct` で読み戻し、
  立体・電荷・同位体・水素の位置まで入力と一致したものだけを返す (一致しなければエラー)。

```bash
cargo run --release -p struct2name -- 'CC(C)O'   # propan-2-ol
cargo run --release -p struct2name -- - < smiles.txt   # 1 行に 1 つ
```

## XYZ からの結合予測

`molrs::xyz` で XYZ を読み書きし、`molrs::perceive` で座標だけから結合・結合次数・
形式電荷・立体を予測して SMILES に戻す。`molrs::roundtrip` は
SMILES → 3D → XYZ → 予測 → 元の分子との照合を 1 回で行う。

```bash
cargo run --release -p molrs --example xyz_roundtrip -- --xyz 'C[C@H](N)C(=O)[O-]'
zcat corpus/struct2name_pubchem.tsv.gz | cargo run --release -p molrs --example xyz_roundtrip
```

- XYZ のコメント行には全電荷 `charge=N` を書く (`--no-charge` で隠せる)。
- 同位体は XYZ に無いので照合しない。元の SMILES が指定していない立体も問わない。
- 等価な極限構造 (イミダゾリウムのどちらの N に `+` を書くか等) は `Resonance` として
  `Exact` と分けて数える。
- 結合長の基準はこのクレートの UFF 配座に合わせてある。実測や量子化学計算の座標での
  一致率は測っていない。

大規模な PubChem 標本での検証の進め方は [RUST_XYZ_ROUNDTRIP_PLAN.md](RUST_XYZ_ROUNDTRIP_PLAN.md)。

## 配位結合

SMILES の `N->[Fe]` / `[Fe]<-N` を RDKit と同じ意味で読む。グラフでは `BondInfo::dative` が付き、
`begin_idx` が供与側になる。供与側の原子価には数えず (`N` は NH3 のまま)、環を作る結合とも
みなさない。正規 SMILES、部分構造検索、CXSMILES の反応と Markush でも向きを区別する。描画と
立体配座ではキレートを環として扱い、図には矢印で、MOL ブロックには結合の種類 9 で書く。
`struct2name` は配位結合のある構造をエラーにする。CXSMILES の `C:` も、書かれた次数によらず
同じ配位結合になる。結合が 3 本あるホウ素への配位 (`CN(C)(C)->B(F)(F)F`) は、RDKit と違って読む。

## SMARTS

`molrs::smarts` の `parse_smarts` で読み、分子ごとに 1 度だけ作る `MolView` と照合する。
一致をすべて返す `smarts_matches`、有無だけを見る `smarts_has_match`、`@` や `/` も見る
`smarts_matches_with_stereo` がある。

```bash
printf 'c[OX2H]\tOc1ccccc1\n' | cargo run --release -p molrs --example smarts -- --pairs
cargo run --release -p molrs --example smarts -- --bench PATTERNS MOLECULES   # 速度を計る
```

- `r<n>` は Daylight / RDKit と同じく「属する最小の環が n 員環」。「n 員環のどれかに属する」は
  `k<n>` と書く。
- RDKit の拡張のうち、範囲 `D{2-3}` `x{2-}` `+{-1}`、`d<n>`、`k<n>`、`z<n>`、`Z<n>`、`^<n>` を読む。
- 配位結合 `->` / `<-` は、供与側から受容側への向きも同じ配位結合にだけ一致する。`-` と
  省略した結合には一致しない (RDKit と同じ)。RDKit は両端が同じ条件なら逆向きにも一致させ、
  `!->` の `!` と環閉じの `->` を無視するが、ここでは書かれたとおりに読む。
- `[C@](F)(Cl)Br` のように H も 4 つ目の隣も書かない中心では、残りの隣を RDKit と同じ場所に
  数える。そのため `[C@H](F)(Cl)Br` とは逆の向きになる。H の付いた中心には `[C@H]` と書く。
- 明示 H も原子として照合する。`D<n>` は H への結合を数えない (RDKit の `d<n>`)。
- `corpus/smarts_synthetic.jsonl.gz` は、乱数で組み立てた分子と式に、RDKit が返す一致を
  付けたもの (実在のデータは含まない)。`corpus/smarts_stereo.jsonl.gz` は立体を含む式の分。

## CXSMILES / Markush 構造

`molrs::cxsmiles` で CXSMILES
([ChemAxon 拡張 SMILES の仕様](https://docs.chemaxon.com/display/docs/formats_chemaxon-extended-smiles-and-smarts-cxsmiles-and-cxsmarts.md))
を読み書きする。仕様書の項目はすべて型付きで読み、書き出しは常に仕様どおりになる。
反応 (`A.B>C>D |f:0.1|`) も読める。

```bash
echo '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' | cargo run --release -p molrs --example cxsmiles
# 仕様から外れた実データを仕様どおりに直す
echo '*C.CCC1=CN=CC=C1 |$R3;;;;;;;;;$,,,m:1:4.5.6.7.8.9' | cargo run --release -p molrs --example cxsmiles -- --lenient
# 可変部分を展開して具体的な分子にする
echo 'CC1=CN=CC=C1.*Cl |m:7:1.2.3.4.5.6|' | cargo run --release -p molrs --example cxsmiles -- --expand
# 図にする (.svg / .png)
cargo run --release -p molrs --example depict -- '*C.CCC1=CN=CC=C1 |$_R3;;;;;;;;;$,m:1:4.5.6.7.8.9|' markush.png
# 反応クエリを当てはめて生成物を作る
cargo run --release -p molrs --example cxreact -- '[C:1][OH:2]>>[C:1][NH2:2]' CCO
```

- `parse_cxsmiles` は仕様どおりの書式だけを受け付ける。RDKit が書く空の項目 (`|$..$,,|`) や
  欄の省略など、実データの崩れは `parse_cxsmiles_lenient` で読む。
- `to_graph` は `C:` (`->` と同じ)、`H:` (結合に含めない)、8 員環以上の `c:` / `t:`、`w:` を反映する。
  座標があれば、くさびや 3 次元座標から立体も決める。向きが決まらない描き方の中心は
  SMILES の `@` のままにする。
- `expand` は `RG:` / `LOG`、`m:`、`Sg:n`、`LN:` を具体的な分子に展開する (`o1:` / `&1:` の
  立体異性体は `ExpandOptions::stereo`)。`n` のような記号の回数は `ExpandOptions::counts` で
  値を渡したときだけ展開し、展開しきれない項目は結果の拡張部に残る。件数の上限 (既定 10,000)
  を超えるとエラー。同じ分子の重複は除かない。反応では、同じ `_Rn` に
  反応全体で同じ基を入れ、両辺にある `m:` や回数の範囲は原子マップで対にする (対が決まら
  なければエラー)。配位結合の `m:` (ハプト配位) は候補すべてに結合を張り、梯子型の
  繰り返し単位は `Sg:` の head/tail 欄の並び順でつなぐ。
- `parse_cxsmarts` で CXSMARTS を読み、`CxSmarts::matches` で照合する
  (`--example cxsmarts`)。`RG:` / `LOG`、`m:`、`LN:`、数字の `Sg:n` も条件に使う。反応の式は
  `CxSmarts::matches_cxsmiles` で、役割と原子マップを Daylight の規則どおりに照合する。
  `C:` は `->` と同じ条件になる。`H:` やハプト配位を含む式は `matches_cxsmiles` で照合する。反応は `CxSmarts::run`
  (`--example cxreact`) で実行でき、一致ごとに生成物を組み立てる (RDKit の
  `RunReactants` と同じ規則。ただし立体を指定したクエリは、分子側にも立体が書かれて
  いなければ一致しない)。
  RDKit と違い、`/` は単結合だけに、`[Se]` は脂肪族の Se だけに一致する (Daylight の定義)。
- `CxSmiles::markush` で、化合物が Markush 構造に含まれるかを調べ、R 基への割り当てを得る
  (`--example markush`)。`parse_cxsmarts` と違い、ケクレ式の環を芳香環とも照合し、図にない
  置換基を認めない。

  ```bash
  echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs --example markush -- \
      '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' 'R1=*OC,*O' 'R2=F,Cl'
  # R1=*OC R2=*Cl
  ```

  R 基の定義は `RG:` か `MarkushOptions::define` で与える。定義のない R 基は任意の基か H、
  環内の `*` は任意の 1 原子になる。`OMe` や `Boc` のような略号はその基として読む。`(R)n` の
  ような記号の回数は 0 から 10 まで試す。R 基どうしの環と、図にない置換基は `MarkushOptions` の `linked` / `extra` で認められる。条件に
  使わなかった項目は `Markush::ignored` で分かる。

  言葉での定義は `MarkushOptions::describe` (コマンドでは `:=`) で、英語か日本語で与える。

  ```bash
  echo 'COc1ccc(Cl)cc1' | cargo run --release -p molrs --example markush -- \
      '*C.*C1=CC=CC=C1 |$R2;;R1;;;;;;$,m:1:4.5.6.7.8|' \
      'R1:=C1-6アルコキシ' 'R2:=hydrogen, halogen or C1-4 alkyl'
  # R1=*OC R2=*Cl
  ```

  `phenyl optionally substituted with 1-3 halogen` や「ハロゲンで置換されていてもよいフェニル」も
  読める。置換されるのは隣の基だけで、置換基の並びは `;` まで続く。書かれていない置換基は
  認めない。`CH2CF3` のような示性式も、リンカーなら「単結合」(SMILES では `**`) も読める。`3,4-difluorophenyl` や
  `5-chloropyridin-2-yl`、`2-hydroxyethyl` の位置番号も区別し (NH のあるアゾールでは互変異性体も同じとみなす)、
  `N(C1-4 alkyl)2` のように結合点の側から書いた式も読める。2 か所でつながる位置には `O, S or NH`、`N or CH`、
  `N-C1-4 alkyl`、`SO2` なども書ける (向きのある `-O-CO-` は読まない)。`linear C1-4 alkyl` は端で
  つながる枝のない鎖、`branched` はそれ以外とする。`-alkyl-phenyl` は左端で、`alkyl-phenyl` は右端で
  つながるものとする。`heteroalkyl` や、番号がどちらの基のものか決まらない `3-chloropropylphenyl` など、読めない語はエラーになる。
  図のラベルに `alkyl` や `C1-C6 alkyl`、`Ar`、`Hal` と書かれていれば、同じように読む
  (`abbreviations` で切れる)。
- `corpus/markush_rdkit.jsonl.gz` は、MarkushGrapher-2-Datasets (CC BY 4.0) の Markush 構造と、
  その R 基を乱数で埋めた化合物に、RDKit だけで求めた「含まれるか」の答えを付けたもの。
- `depict::depict_svg` / `depict_png` は CXSMILES と反応もそのまま描く (`CxSmiles` からは
  `depict_cxsmiles_svg` / `depict_cxsmiles_png`)。R 基の番号は上付き、`CO2Me` などの個数は下付きにし、
  `_AP1` は波線、`Sg:` / `LN:` は括弧、`RG:` は構造の下の「R¹ = …」になる。`m:` は環の辺を横切る結合で
  描き、候補が 1 つの環全体でないときは候補の原子に丸を付ける。座標が書かれていても図は引き直す。
  孤立電子対 (`lp:`) と原子の値 (`$_AV:$`, `atomProp:`) は描かない。
  芳香環を交互の二重結合でなく円で描くには `Style::with_aromatic_circles` を使う
  (`depict` の例では `--circle`)。円にするのは 6π 電子の環で、二重結合が環の外へ出ないものだけ。
  ピリドンやキノン、アズレン、ポルフィリンの環は二重結合のまま描く。
- 同じクエリや分子を何度も使うなら、`CxSmarts::matcher` と `CxTarget` で用意を 1 度に済ませる。
- `corpus/cxsmiles_rdkit.jsonl.gz` は
  [MarkushGrapher-2-Datasets](https://huggingface.co/datasets/docling-project/MarkushGrapher-2-Datasets)
  (CC BY 4.0) の標本に RDKit の読み取り結果を付けたもの。
- `corpus/cxreact_rdkit.jsonl.gz` は `CxSmarts::run` のゲート用で、SmartReact と
  AiZynthFinder の USPTO retro テンプレート (MIT) を反応例や `corpus/corpus.jsonl` の
  分子に当て、RDKit の `RunReactants` の生成物を InChI で持つ (立体を指定した反応物
  クエリは除く)。梯子型の繰り返しとハプト配位の展開は、RDKit に対応する機能がないので
  仕様書の例と手作りの例で確かめている。
- `corpus/cxsmarts_rdkit.jsonl.gz` は [SmartReact](https://github.com/MolecularAI/smartreact)
  (Apache-2.0) の反応テンプレートと反応例、RDKit (BSD-3-Clause) のフィルタの SMARTS に、RDKit
  での一致数を付けたもの。

## テスト

```bash
cargo test                             # 全ゲート (rdkit_compat 7453 分子 全数一致 ほか)
cargo test --release --test conformer_gate  # 3D 性質ゲート (release のみ)
cargo test --release --test xyz_roundtrip_gate  # XYZ 往復ゲート (全件は release のみ)
cargo clippy --all-targets -- -D warnings
```

## 位相指数

`molrs::topology` は 1570 個の位相指数 (Wiener, Zagreb, Randić, Balaban J, Hosoya Z,
Kier-Hall χ/κ, Szeged, Kirchhoff, 情報量, 行列スペクトル, 自己相関, E-state, ETA など 11 族)
を計算する。定義の規約と、mordred / RDKit との意図的な相違点はモジュールの rustdoc を参照。

```bash
cargo run --release --example topological_indices -- 'CC(C)C'   # JSON Lines で出力
cargo test --release --test topological_gate                    # mordred / RDKit / 参照実装との照合
```

フィクスチャ `corpus/topological_indices.jsonl.gz` は `tools/topological_oracle.py` で採取する。
