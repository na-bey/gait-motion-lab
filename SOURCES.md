# 由来と適用範囲

歩行・走行の関数は Gait Motion のローカル試作をもとに、外部の波形表やプロジェクトのフォルダ構造に依存せず動くよう整理しました。ビューア、テスト、説明文を含む本リポジトリ全体に [MITライセンス](LICENSE) を適用しています。元の計算コードの著作権表示も [engine/LICENSE](engine/LICENSE) に残しています。参照先の論文・データには各配布元の利用条件が適用されます。

## 参照した資料と加工

- [産総研の1997–98年の身体寸法統計、青年女性群](https://www.airc.aist.go.jp/dhrt/97-98/stat-yf.pdf) を成人女性例の身長の参考にしました。表面から測る寸法をそのまま股関節中心間距離に置き換えていません。
- Qichang Mei、[Raw dataset of marker trajectories and ground reaction forces in CSV format, v2](https://doi.org/10.17608/k6.auckland.27015298.v2)、[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。旧試作では接地区間を切り出し、時間と鉛直力を正規化して集計しました。今回の鉛直力の基本波形は直接関数で作ります。元の101点の表は含みません。
- [小児の速度別の三次元歩行データに関する論文](https://doi.org/10.1016/j.dib.2023.109142) と [対応するOSFの記録](https://osf.io/3xqew/) は旧試作で膝の比較に使いました。旧版の参照波形、計測記録、試験用データを配布物に含めていません。論文とデータの利用条件はそれぞれの配布元を参照してください。
- Reed Ferber ほかの[データ記述論文](https://doi.org/10.1038/s41597-024-04011-7)、Allan Brett、Reed Ferber、Reginaldo Fukuchi、Sean Osis、Blayne Hettinga、[Running Injury Clinic Kinematic Dataset, v2](https://doi.org/10.25452/figshare.plus.24255795.v2)、[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。以前の移植試験で一部の成人女性の記録から剛体回転や左右幅を独自に集計し、目標値との比較に使いました。モデルやその移植結果は含みません。
- [Hofの論文](https://doi.org/10.1016/j.jbiomech.2005.12.016) は重心、支持点、角運動量の関係を考える際の参考です。コード内の接触条件や荷重配分はこの教材固有の仮定です。

従来の調整結果を新しい生成器の実測精度として扱わないでください。ここでの検査は合成動作の内部整合性を対象にします。
