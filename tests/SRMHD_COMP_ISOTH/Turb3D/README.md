# SRMHD の駆動乱流

V1 §7.3 と図14で使う [log16](cases/log16/) と [strang16](cases/strang16/) の入力です。
Calliope の2実行は 64³、Θ = 0.01、σ₀ = 10、MPI 4ランクで、同じ初期場、固定刻み、密度ジャンプ正則化、OU 外力系列を使い、16 Alfvén 交差時間を26,624ステップで進めました。
[質量収支](comparison.json) に、半刻みと中央更新の寄与、および共通の OU 系列の SHA-256 があります。
[実行版と開始場の準備](../stages/paper_build/README.md) に、ケースを別ディレクトリへ展開する方法があります。

## 図

[論文の図14](fig/srmhd_driven_mass.pdf) は、[符号付き質量変化の全時系列](figdata/mass_history.npz) を使います。
NumPy と Matplotlib が入った環境で、リポジトリの根から次を実行します。

```sh
python3 tests/SRMHD_COMP_ISOTH/Turb3D/plot_turb3d.py
```

出力先は既定で `fig/srmhd_driven_mass.pdf` です。`--output` で変更できます。
保存量表、出力の照合と報告は `runs/research_srmhd_strang_fresh16_20261216/` に、解析のコードは `tasks/SRMHD_COMP_ISOTH/strang_fresh16_20261216/` にあります。
両方ともリポジトリの根からの相対パスです。

紙面の付録 G にあるセンサーの短時間試験は [RJD](RJD/README.md) にあります。
Gallope の H100 移植試験の保存量と合否は `tasks/SRMHD_COMP_ISOTH/gallope_port_20261217/gpu_check/validated.json` にあります。こちらは128ステップの GPU 検証です。
