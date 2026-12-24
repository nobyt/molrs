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

```bash
cargo test                             # 全ゲート (rdkit_compat 7453 分子 全数一致 ほか)
cargo test --release --test conformer_gate  # 3D 性質ゲート (release のみ)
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
