# 入力仕様

詳細仕様は [../SPEC.md](../SPEC.md) を一次ドラフトとします。現在の MVP は、
SPEC の `field_snapshot.h5`, `charging_lut.h5`, `release_kernel.h5` を読みます。
`beach_charge_history.h5` については、読み込みと target 総電荷の計算だけを
実装済みです。

- simulation: 時間刻み、最大 step、出力間隔、再スタート設定。
- dust: 半径、密度、質量、電荷、サイズ分布、放出分布。
- fields: 一様場、格子場、外部シミュレーション出力の参照。
- charging: 一定電荷、電流バランス、二次電子放出などの帯電モデル。
- boundaries: 計算領域、物体形状、衝突時の扱い。
- output: 軌道、衝突イベント、統計量、スナップショット。

`configs/example_drift.toml` と `configs/example_release_kernel.toml` は
SPEC.md の設定例を元にした初期設定です。仕様が固まったら、この文書にキーごとの
単位、既定値、schema version を記録します。
