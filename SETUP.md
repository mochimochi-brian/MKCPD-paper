# 計算環境と RuCPD の準備

以下は 2026 年 10 月に Ubuntu 24.04.5 x86_64 で確認した手順です。科学計算と図の作成には別々の Python 環境を使用します。

## Python

実行時の全 42 パッケージは [requirements-clean.txt](requirements-clean.txt) に固定。
HomCloud は 4.0.0 を保持。SciPy は Python 3.9 の Linux wheel がある 1.10.1 を使用し、
旧環境の 1.5.3 から変更した。数値出力の全件一致は後述の実行記録で確認した。

HomCloud 4.0.0 の Linux wheel は配布されていないためソースビルドが必要。
通常の Ubuntu 環境では GCC/G++、Boost、CGAL、GMP、MPFR の開発パッケージを用意する。
今回 OS パッケージを変更せず、次の deb を作業用ディレクトリにダウンロード・展開した。

| パッケージ | バージョン | SHA-256 |
|---|---|---|
| libcgal-dev | 5.6-1build3 | 4ad9d51506d42089b3cf14adfb8b9d9d79a9d32fc08f649feaf4b95f6e28cfb0 |
| libmpfr-dev | 4.2.1-1build1.1 | 362fcdeb7dff545af83e65a3a972519185efd4a231c23e13d519cf97a5c8e3e4 |
| libeigen3-dev | 3.4.0-4build0.1 | 56c05756bd5bf1e7d1c30ea545786a51684b3c796f8289b20cc803b2f1e6f754 |

G++ 13.3.0 では HomCloud 4.0.0 の旧ソースに `<cstdint>` が不足するため、
`CXXFLAGS='-include cstdint'` を付けて成功した。HomCloud のソース自体は編集していない。
最初のヘッダ不足・標準ヘッダ不足による失敗は、再生成の成功記録と混同しない。

以下はリポジトリルートから、新しい作業ディレクトリを指定して実行する手順。
`uv`、Git、GCC/G++、Boost/GMP の開発環境と MPFR 実行ライブラリが前提。

```sh
# 同名ディレクトリを再利用しないこと
mkdir /tmp/mkcpd-install-example
cd /tmp/mkcpd-install-example
apt-get download libcgal-dev=5.6-1build3 libmpfr-dev=4.2.1-1build1.1 libeigen3-dev=3.4.0-4build0.1
for deb in ./*.deb; do dpkg-deb -x "$deb" deps; done
uv python install 3.9.25
uv venv --python 3.9.25 venv
# 以下の /path/to/MKCPD はチェックアウトの絶対パスに置き換える
CC=/usr/bin/gcc CXX=/usr/bin/g++ CXXFLAGS='-include cstdint' \
CPATH="$PWD/deps/usr/include" LIBRARY_PATH="$PWD/deps/usr/lib/x86_64-linux-gnu" \
uv pip install --python venv/bin/python -r /path/to/MKCPD/requirements-clean.txt
```

実行パッケージは固定済み。HomCloud の PEP 517 ビルド用 setuptools / wheel / numpy
は解決時のものを使用しており、wheel 自体のビット単位の再現を保証する lock ではない。
今回は新規ビルドした環境で全科学テキストが一致することを受け入れ条件とした。

## RuCPD

- 上流: https://bitbucket.org/tda-homcloud/rucpd.git
- ソース: `119ee17f53e83c9d94629e3f3229ac196365600e`
- Cargo.lock SHA-256: `3467e98b4a0394e60879c04ab2555f38cf357fb0a4432677fca4c52df9dc1ab9`
- FZZ: `b4a076c33d4bfd8a2af06f1389429ad538c225e2`
- PHAT: `ca9dc645221dcdf42ecf7bb171983b6a819a468d`
- Eigen: `3147391d946bb4b6c68edd901f2add6ac1f31f8c`（workspace の固定値。cpd のビルドでは未使用）
- Rust / Cargo: 1.80.0、C++: GCC 13.3.0、`cargo build --locked --release -p rucpd-cpd`

確認済みローカル Git の各固定コミットを `git archive` で新規ディレクトリに展開し、
空の Cargo target ディレクトリでビルドした。Cargo のダウンロードキャッシュのみ再使用し、
以前のビルド成果物は使用していない。ネットワークから取得する場合の手順は以下。
FZZ の利用・再配布条件は [外部依存の利用条件](NOTICE.md) を先に確認する。

```sh
git clone --no-checkout https://bitbucket.org/tda-homcloud/rucpd.git rucpd-source
cd rucpd-source
git checkout --detach 119ee17f53e83c9d94629e3f3229ac196365600e
git submodule update --init external_projects/fzz external_projects/phat
# rustup なら cargo +1.80.0 を使用できる。検証では既存の Rust 1.80.0 を PATH に指定した。
CC=/usr/bin/gcc CXX=/usr/bin/g++ cargo +1.80.0 build --locked --release -p rucpd-cpd
```

## cPD の描画環境

Python 3.11.3 の別環境に、配布物のルートから以下のように依存を導入する。

```sh
uv python install 3.11.3
uv venv --python 3.11.3 /tmp/mkcpd-install-example/plot-venv
uv pip install --python /tmp/mkcpd-install-example/plot-venv/bin/python -r requirements-rendering.txt
```

実行時には、計算用 Python で [tools/reproduce.py](tools/reproduce.py) を起動し、`--plot-python` に描画用 Python、`--rucpd` にビルドした実行ファイルを指定する。検証済みバイナリとハッシュが異なるビルドは、再計算を始める前に全 29 ケースの 0 次・1 次の cPD（58 出力）と照合する。実行例は [README](README.md) にある。
