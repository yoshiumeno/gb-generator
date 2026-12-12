# GB Generator

[English](README.md) | [学生演習用チュートリアル（PDF）](docs/GB_Generator_Tutorial.pdf)

立方晶の対称傾角粒界の原子モデルを作成するPython/Tkinterツールです。[mdspass3](https://github.com/yoshiumeno/mdspass3) の学生演習に加え、Extended XYZによる他の計算環境での初期構造作成にも利用できます。

![Linuxでの実行画面](docs/screenshot.png)

## ダウンロード・起動（v1.5）

[v1.5のRelease](https://github.com/yoshiumeno/gb-generator/releases/tag/v1.5)から `gb_generator_v1_5.zip` をダウンロードして展開し、端末（Windowsの場合はAnaconda Promptなど）で `gb_generator` フォルダに移動します。Python 3とTkinterが必要です。LinuxでTkinterがない場合は `python3-tk` 等を導入してください。

```sh
python -m pip install -r requirements.txt
python gb_gui.py
```

WindowsではPythonにPATHが通っていれば `start_gb.bat` でも起動できます。exe版は同梱していません。最初は[学生演習用チュートリアル](docs/GB_Generator_Tutorial.pdf)をご利用ください。

## 対応範囲

| 結晶構造 | 材料例 |
| --- | --- |
| FCC | Al, Cu, Ni, Au, Ag, Pd, Pt |
| BCC | Fe, Mo, Ta, W |
| SC | 任意設定・幾何学的検証用 |
| Diamond | Si, Ge, C |
| Zinc blende | 3C-SiC, GaAs, ZnS |
| Rock salt | MgO, NaCl, CaO |
| B2 | NiAl, CsCl |
| 理想立方晶Perovskite | SrTiO3, BaTiO3, KTaO3 |

回転軸系は[001]、[110]、[111]。粒界プリセットまたは整数対m,nを指定します。任意設定モードでは材料を変更できます。格子定数は手動で確認してください。[110]系の実際の共通回転軸は[1 -1 0]です。

## 基本操作

1. 結晶構造、材料、格子定数、粒界を選択します。
2. セル繰返し数（nzは片方の粒の厚さ）、面内相対変位、ギャップ、近接原子除去閾値を設定します。
3. Generate / preview で原子数、最小原子間距離、組成を確認します。
4. CONFIG、Extended XYZ、CSV、PNG、JSONを保存します。異なる条件は別フォルダに保存してください。

回転軸はセルのy方向、粒界面法線はz方向です。全方向PBCでは粒界が2面あります。プレビューはy方向からの投影図です。

## コマンドライン・テスト

```sh
python generate_gb.py --structure FCC --element Al --axis 001 --m 3 --n 1 --output results
python generate_gb.py --help
python -m unittest -v
```

## 注意事項

- 生成するのは未緩和の初期構造です。MD実行前に最小原子間距離を確認してください。
- Σ値は母体ブラベー格子に対する値です。多元素系の原子サイトの一致や2面の粒界の等価性は保証しません。
- 原子除去は一方の粒を優先する共通距離閾値方式です。化学量論や電荷中性は保証しません。
- 格子定数の初期値は目安です。CONFIGのポテンシャル指定は動作保証ではなく、UNSET UNSETは構造テンプレートです。
- セルは最小周期セルとは限りません。除去前10万原子、m,n最大100、候補格子点400万の上限があります。
- 理想立方晶のみ対応し、ねじり粒界、一般の非対称粒界、非立方晶歪み、コアシェルモデルは対象外です。
- Linuxでのテスト実施済み。Windows/macOSのGUIとmdspass3実機での読み込み・緩和は未検証です。

[開発履歴](CHANGELOG.md)もご参照ください。
