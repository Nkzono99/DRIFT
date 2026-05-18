# 開発ガイド

## 環境

```bash
python -m venv .venv
.venv/bin/pip install --upgrade pip setuptools wheel
.venv/bin/pip install -e .
```

Fortran だけ確認する場合は Python 環境なしでも進められます。

```bash
fpm build
fpm test
```

共有ライブラリを Python package に同期する場合は:

```bash
make
```

## テスト

`test/test_*.f90` を 1 ファイル 1 program の単位で追加します。小さな数値
挙動は `test/test_helpers.f90` の assertion helper を使って検証します。

## 仕様追加時の方針

1. 仕様から公開 API を先に決める。
2. Fortran core に閉じる型と手続きを追加する。
3. 必要なものだけ `src/api/` の `bind(c)` に出す。
4. Python wrapper の `argtypes`、dtype、配列形状を同時に更新する。
5. docs と README の例を実装と同じタイミングで更新する。

