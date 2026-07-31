# CubeSat Electrical Power System Simulator — Project Report
# CubeSat電源系（EPS）シミュレーター — プロジェクトレポート

**Author / 著者:** Joan Pallarès — Electrical Engineer, MSc Computational & Mathematical Engineering
**Repository:** see `README.md` for setup, code structure, and how to run each script.
**Scope:** this document is a condensed recap of the whole project — summary, methodology, results, and conclusions — so it can be read without going through every script in `src/` and `tests/`. Full technical detail and reproduction instructions stay in `README.md`.
**日本語について:** 日本語訳は AI（ChatGPT）によって作成されました。技術的なニュアンスの誤りがあれば、英語版を正としてください。

---

## 1. Executive Summary / 概要

**EN —** This project is a simulation of a CubeSat (1U/3U) Electrical Power System (EPS), built in Python (numpy/scipy/matplotlib) to bridge an EE/systems-validation background into spacecraft power engineering. It models, in six progressive stages, a solar array (single-diode model), a Li-ion battery pack, an MPPT controller, a power distribution unit (PDU) with prioritized loads, a simplified LEO orbit, and extending beyond the original scope multi-year battery/solar-cell aging on a small 5-panel spacecraft, comparing an unserviced (CubeSat-like) platform against a serviced (station-like, periodic battery replacement) one. Every component is calibrated against a real datasheet or a standard published source, not arbitrary numbers, and every session includes an explicit validation step against known reference values.

**JA —** 本プロジェクトは、CubeSat（1U/3U）の電源系（EPS: Electrical Power System）をPython（numpy/scipy/matplotlib）でシミュレートした個人学習プロジェクトである。電気系エンジニア・システム検証のバックグラウンドを、宇宙機の電源工学の知識へと橋渡しすることを目的としている。6段階に分けて、太陽電池アレイ（シングルダイオードモデル）、リチウムイオン電池パック、MPPT（最大電力点追従）コントローラ、優先度付き負荷を持つ電力分配ユニット（PDU）、簡易低軌道（LEO）モデルを構築し、さらに当初の範囲を超えて、5枚のパネルを持つ小型宇宙機における複数年にわたるバッテリー・太陽電池の経年劣化をモデル化し、保守不可能なプラットフォーム（CubeSat的）と保守可能なプラットフォーム（定期的なバッテリー交換を行う宇宙ステーション的）を比較した。すべてのコンポーネントは、恣意的な数値ではなく、実在するデータシートまたは公開された文献によって較正されており、各セッションには既知の基準値に対する明示的な検証ステップが含まれている。

---

## 2. Motivation & Scope / 動機と範囲

**EN —** Goal: build aerospace-engineering skills and a public portfolio project, starting from a solid circuits/EMC/systems-validation background but no prior spacecraft-specific experience. Deliverable: a working simulation with I-V/P-V curves, battery SoC over multiple orbits, and a power budget table, published on GitHub with clear documentation.

**JA —** 目的：回路・EMC・システム検証の確かな基礎知識を持ちながらも宇宙機特有の実務経験がない状態から、航空宇宙工学のスキルとポートフォリオ用の公開プロジェクトを構築すること。成果物：I-V/P-V曲線、複数周回にわたるバッテリーSoC、電力収支表を含む動作するシミュレーションを、明確なドキュメントとともにGitHubに公開する。

---

## 3. Methodology & Results by Session / セッション別の手法と結果

### Session 1 — Solar Cell (single-diode model) / 太陽電池（シングルダイオードモデル）

**EN**
- **Expected:** a working single-diode solar cell model with I-V/P-V curves.
- **Done:** implemented the standard 5-parameter single-diode equivalent circuit; extracted `(n, Rs, Rsh, Iph, I0)` from a real datasheet using the classic translation method (2×2 linear system for `Iph`/`I0` from the Isc/Voc points + nonlinear least-squares fit of `(n, Rs, Rsh)` against the MPP), following Villalva et al. (2009). Added irradiance/temperature translation (De Soto et al., 2006 style) for later orbit coupling.
- **Reference component:** AZUR SPACE 3G30A (triple-junction GaAs, space-grade, BOL).
- **Result:** Isc, Voc, Pmax matched to ~0% error; Vmp/Imp matched to <0.2% error; Fill Factor ≈ 0.867 (consistent with this cell class).

**JA**
- **想定していたこと：** I-V/P-V曲線を持つ、動作するシングルダイオード太陽電池モデル。
- **実施内容：** 標準的な5パラメータ・シングルダイオード等価回路を実装。実データシートから `(n, Rs, Rsh, Iph, I0)` を、古典的な変換法（Isc/Voc点から `Iph`/`I0` を求める2×2線形連立方程式＋MPPに対する `(n, Rs, Rsh)` の非線形最小二乗フィッティング）で抽出。Villalva et al. (2009) の手法に基づく。後の軌道モデルとの結合のため、De Soto et al. (2006) 型の照度・温度換算式も追加。
- **基準コンポーネント：** AZUR SPACE 3G30A（宇宙用トリプルジャンクションGaAs、BOL）。
- **結果：** Isc、Voc、Pmaxは誤差ほぼ0%で一致。Vmp/Imp誤差0.2%未満。フィルファクター≈0.867（このセル種として妥当な値）。

### Session 2 — Li-ion Battery Pack / リチウムイオン電池パック

**EN**
- **Expected:** charge/discharge dynamics of a Li-ion battery pack.
- **Done:** 1st-order Thevenin equivalent circuit (R0 + R1‖C1), coulomb counting for SoC, CC-CV charge simulation, constant-current and constant-power discharge simulation, Ns×Np pack wrapper.
- **Reference component:** Panasonic NCR18650B (3.2 Ah, 3.6 V nominal).
- **Caveat flagged explicitly in the code:** no public point-by-point OCV-SoC table was available for this cell, so OCV(SoC) uses a phenomenological tanh "S-curve" anchored to the datasheet's known endpoints (4.20 V full charge, ~3.0 V near-empty), not a lab-measured curve. Internal resistance (~65 mΩ) is a literature-typical estimate, not an official datasheet spec.
- **Result:** discharge tests at 0.2C/0.5C/1C delivered ~100% of rated capacity with voltage sag increasing with C-rate as expected; CC-CV charge reached 4.20 V with correct current taper to the 65 mA cut-off.

**JA**
- **想定していたこと：** リチウムイオン電池パックの充放電ダイナミクス。
- **実施内容：** 1次テブナン等価回路（R0 + R1‖C1）、SoCのクーロンカウンティング、CC-CV充電シミュレーション、定電流・定電力放電シミュレーション、Ns×Npパック構成のラッパーを実装。
- **基準コンポーネント：** Panasonic NCR18650B（3.2 Ah、公称3.6 V）。
- **コード中に明記した注意点：** このセルの公開されたOCV-SoCの実測テーブルは見つからなかったため、OCV(SoC)はデータシートの既知の2点（満充電4.20 V、ほぼ空の状態で約3.0 V）を基準にした現象論的なtanh「S字カーブ」を使用しており、実験室で実測したカーブではない。内部抵抗（約65 mΩ）も公式データシートの仕様値ではなく、文献に基づく典型値の推定である。
- **結果：** 0.2C/0.5C/1Cでの放電試験では定格容量の約100%を放電でき、C-レートが上がるほど電圧降下が大きくなるという想定通りの挙動を確認。CC-CV充電では4.20 Vに到達し、65 mAのカットオフまで正しく電流がテーパーした。

### Session 3 — MPPT Controller / MPPTコントローラ

**EN**
- **Expected:** an MPPT controller (P&O or Incremental Conductance).
- **Done:** implemented both Perturb & Observe and Incremental Conductance (Esram & Chapman, 2007, survey both as the two classic approaches), benchmarked against the true MPP under a stepped irradiance profile (simulated passing shadows).
- **Result:** tracking efficiency 98.6%–99.6% depending on algorithm/step size. A counter-intuitive but physically correct result: a *smaller* P&O step size gave *lower* efficiency than a larger one, because under frequent irradiance steps the slower re-convergence after each step outweighed the benefit of less steady-state ripple — a real trade-off, not a bug.
- **Scope note:** the DC-DC converter itself is not modeled yet (Session 4); the controller sets the array operating voltage ideally/instantaneously, isolating algorithm performance from converter dynamics.

**JA**
- **想定していたこと：** MPPTコントローラ（P&Oまたは電導度増分法）。
- **実施内容：** Perturb & Observe（P&O）とIncremental Conductance（電導度増分法）の両方を実装（Esram & Chapman (2007) のサーベイでも古典的な2手法として紹介されている）。階段状に変化する照度プロファイル（雲や構造物の影を模擬）のもとで、真のMPPと比較してベンチマークした。
- **結果：** アルゴリズム・ステップ幅により追従効率は98.6%〜99.6%。直感に反するが物理的には正しい結果として、P&Oのステップ幅を*小さく*すると、大きくした場合よりも効率が*低くなる*現象を確認した。これは、照度が頻繁に変化する条件下では、定常状態のリップルが小さい利点よりも、各変化後の再収束が遅いことによる損失の方が大きいためであり、バグではなく実際のトレードオフである。
- **範囲に関する注記：** DC-DCコンバータ自体はまだモデル化していない（セッション4で対応）。コントローラはアレイの動作電圧を理想的・瞬時に設定するものとし、コンバータのダイナミクスとアルゴリズム性能を切り分けている。

### Session 4 — Power Bus / PDU / 電力バス・PDU

**EN**
- **Expected:** power regulation and distribution to subsystems (OBC, COMMS, ADCS).
- **Done:** a `PowerDistributionUnit` performing power balance every timestep (solar surplus charges the battery through converter-efficiency losses; deficits are drawn from the battery; loads are shed by priority COMMS/ADCS first, OBC never when the battery nears its discharge cut-off).
- **Result — nominal scenario:** +4 W average margin, SoC healthy, zero shedding. **Result — stressed scenario** (undersized array, low starting SoC, long eclipse): 26 shed/restore event pairs, and OBC power never dropped below its nominal 0.6 W, confirming the priority logic actually protects the essential subsystem under duress, not just in the easy case.
- **Load power figures** (OBC ~0.6 W, ADCS ~1.0 W, COMMS ~0.3–3 W burst) are illustrative representative values for a 3U CubeSat, not tied to one specific commercial board.

**JA**
- **想定していたこと：** OBC、COMMS、ADCSへの電力レギュレーションと分配。
- **実施内容：** 各タイムステップで電力収支を計算する `PowerDistributionUnit` を実装（太陽光の余剰分はコンバータ効率損失を考慮してバッテリーを充電し、不足分はバッテリーから供給。バッテリーが放電カットオフに近づくと、優先度に基づいて負荷を遮断する — COMMS/ADCSを先に、OBCは絶対に遮断しない）。
- **結果（通常シナリオ）：** 平均+4Wのマージンがあり、SoCは健全な範囲を維持し、負荷遮断はゼロ。**結果（負荷過酷シナリオ）**（アレイを小さく、初期SoCを低く、食を長く設定）：遮断・復帰イベントが26回発生したが、OBCの供給電力は定格の0.6Wを一度も下回らず、優先度ロジックが「楽な場合」だけでなく実際に厳しい条件下でも重要サブシステムを保護できることを確認した。
- **負荷電力の数値**（OBC 約0.6W、ADCS 約1.0W、COMMS 約0.3〜3Wのバースト）は、3U CubeSatの代表的な例示値であり、特定の市販ボードに基づくものではない。

### Session 5 — LEO Orbit & Full Mission Integration / LEO軌道と全体統合

**EN**
- **Expected:** orbital power budget analysis (eclipse vs. sunlit periods based on a simplified LEO orbit), the project's original end goal.
- **Done:** orbital period via Kepler's third law; eclipse fraction via the standard cylindrical-shadow formula as a function of altitude and beta angle (Wertz & Larson, SMAD, 3rd ed., 1999); the resulting irradiance profile drives the full pipeline (array → MPPT efficiency → PDU → battery → loads) across multiple real orbits.
- **Result:** for a 500 km / 30° beta-angle orbit (period 94.6 min, 35.8% eclipse), 5-orbit simulation shows SoC rising from 80% toward ~90% in a sawtooth pattern (charge in sunlight, discharge in eclipse), flattening correctly near full charge due to the CV-style voltage cap.
- **Bug found and fixed during this integration:** a sign-convention error in the Session 4 charging logic meant the battery current solver was (silently) always clamped to zero during charging — the battery *never actually charged*, even with a positive average power margin. This was invisible in Session 4's single-orbit tests and only surfaced once a multi-orbit run showed SoC failing to recover during sunlit periods. This is flagged here deliberately: catching this kind of integration-level bug, which unit-level tests didn't expose, is itself one of the project's useful engineering lessons.

**JA**
- **想定していたこと：** 簡易LEO軌道に基づく食（eclipse）と日照（sunlit）期間を考慮した軌道電力収支解析 — 本プロジェクト当初からの最終目標。
- **実施内容：** ケプラーの第三法則による軌道周期の計算。標準的な円筒影モデルによる、高度とベータ角の関数としての食分率の計算（Wertz & Larson, SMAD 第3版, 1999年）。得られた照度プロファイルにより、パイプライン全体（アレイ→MPPT効率→PDU→バッテリー→負荷）を複数の実軌道にわたって駆動。
- **結果：** 高度500km・ベータ角30°の軌道（周期94.6分、食分率35.8%）について、5周回シミュレーションではSoCが80%から約90%まで、鋸歯状パターン（日照時に充電、食時に放電）で上昇し、CV方式の電圧上限により満充電付近で正しく頭打ちになることを確認。
- **この統合作業中に発見・修正したバグ：** セッション4の充電ロジックに符号の取り違えがあり、充電時のバッテリー電流ソルバーが常に（気づかれないまま）ゼロにクランプされていた — 平均電力マージンが正であっても、バッテリーは実際には*一度も充電されていなかった*。これはセッション4の単一周回テストでは表面化せず、複数周回のシミュレーションでSoCが日照期間中に回復しないことが判明して初めて発覚した。ここであえて明記するのは、単体テストでは検出できなかったこの種の統合レベルのバグを発見できたこと自体が、本プロジェクトの有益な教訓の一つだからである。

### Session 6 — Long-Duration Mission Lifetime & Maintenance / 長期ミッション寿命と保守 (extension beyond the original 5-session plan)

**EN**
- **Motivation:** the project's original question, made explicit: can a solar-powered Li-ion EPS realistically support 2-3 years in orbit? Proposed as a visual extension, a small 5-panel spinning "ship", plus a real engineering question about serviced vs. unserviced platforms.
- **Done:** added `aging.py` (battery cycle aging via a DoD-dependent stress function; battery calendar aging; solar-cell radiation degradation, all calibrated to published sources, not invented) and `spacecraft.py` (5 body-mounted panels, simple spin-attitude illumination model). A two-timescale simulation (one full-fidelity representative orbit per week, scaled to update slow aging state) makes a 3-year simulation tractable in ~30 seconds instead of requiring 10,000+ full-fidelity orbits.
- **Result:** a **nominal, well-margined battery** (3.2 Ah, ~5% depth-of-discharge per orbit) ends a 3-year simulation at 91.6% state-of-health, comfortably survives, directly answering the motivating question. An **undersized battery** (1.0 Ah, ~18% DoD/orbit) run **unserviced** (CubeSat-like) crosses the 80%-capacity end-of-life threshold at day 973 (~2.7 years), fails just short of 3 years; the *same* undersized battery run **serviced** (station-like, periodic replacement triggered at 90% SoH) receives 2 replacements over 3 years and ends at 99.5% SoH, survives comfortably. This is the clearest demonstration in the project of why serviceable and unserviceable platforms are engineered to different margins.
- **Every degradation rate is sourced, not assumed:** cycle-aging stress function from Xu (2022); calendar-aging rate from Keil et al. (2016); solar-cell LEO degradation rate from Kenzhegarayeva et al. (2025), see References.
- **Scope note:** only the battery is modeled as serviceable (realistic, replacing solar panels in orbit is far harder than swapping a battery); spacecraft attitude (the spin) and orbital eclipse timing are not 3D-coupled, a deliberate simplification at this project's level of fidelity.

**JA**
- **動機：** 本プロジェクト当初からの問いを明確な形にしたもの：太陽光発電とリチウムイオン電池によるEPSは、実際に2〜3年の軌道上運用に耐えられるのか？ 視覚的な拡張として、5枚のパネルを持つ小型のスピン安定「宇宙船」を提案し、あわせて保守可能なプラットフォームと保守不可能なプラットフォームに関する実践的な工学的問いも扱った。
- **実施内容：** `aging.py`（DoD依存のストレス関数によるバッテリーのサイクル劣化、バッテリーのカレンダー劣化、太陽電池の放射線劣化を実装。いずれも創作した数値ではなく、公開文献に基づいて較正）と `spacecraft.py`（機体に取り付けた5枚のパネルと、単純なスピン姿勢による照度モデル）を追加。2段階の時間スケールによるシミュレーション（週に1回、その時点のパラメータで高精度な代表的軌道を1周分シミュレートし、その結果でゆっくり変化する劣化状態を更新）により、10,000周回以上のフル精度シミュレーションを行うことなく、3年間のシミュレーションを約30秒で実行可能にした。
- **結果：** **余裕を持たせた定格バッテリー**（3.2 Ah、1周回あたりのDoD約5%）は、3年間のシミュレーション終了時点でSoH（健全度）91.6%を維持し、問いに対して直接的な「イエス」の答えを示した。**過小サイジングされたバッテリー**（1.0 Ah、1周回あたりのDoD約18%）を**保守なし**（CubeSat的）で運用した場合、973日目（約2.7年）で容量80%のEOL閾値に達し、3年にわずかに届かず故障した。一方、*同じ*過小サイジングのバッテリーを**保守あり**（宇宙ステーション的、SoHが90%に達すると交換）で運用すると、3年間で2回の交換を経てSoH 99.5%で終了し、問題なく生き延びた。これは、保守可能なプラットフォームと保守不可能なプラットフォームが異なるマージンで設計される理由を、本プロジェクトの中で最も明確に示す結果である。
- **すべての劣化率は推定ではなく出典に基づく：** サイクル劣化のストレス関数はXu (2022)、カレンダー劣化率はKeil et al. (2016)、LEOにおける太陽電池の劣化率はKenzhegarayeva et al. (2025) による（参考文献を参照）。
- **範囲に関する注記：** 保守可能としてモデル化しているのはバッテリーのみである（軌道上での太陽電池パネルの交換はバッテリー交換よりもはるかに困難であるため、これは現実的な設定である）。また、宇宙機の姿勢（スピン）と軌道上の食のタイミングは3次元的に結合されておらず、これは本プロジェクトの精度レベルにおける意図的な簡略化である。

---

## 4. Conclusions / 結論

**EN**
1. A system-level EPS simulation can be built to a useful level of fidelity using only public datasheets and standard published sources, no proprietary data needed, as long as every simplifying assumption is stated explicitly (this report and the code docstrings do so throughout).
2. The most valuable bugs were found at *integration* boundaries (single-session tests all passed; the charging bug only appeared once orbits were chained together), which matches real EPS validation practice: subsystem-level tests are necessary but not sufficient, system-level/long-duration tests catch a different class of error.
3. Engineering trade-offs that look counter-intuitive in isolation (smaller MPPT step size performing worse) make sense once the full dynamic context (how often the input changes) is considered, a useful reminder against tuning parameters against static benchmarks alone.
4. The project's six sessions map directly onto how a real CubeSat EPS is decomposed for preliminary design: source → storage → power tracking → distribution/protection → orbital duty cycle → long-term lifetime. That structure, not just the code, is a transferable takeaway.
5. "Can this survive 2-3 years?" doesn't have a single answer, it depends entirely on margin. The *same* battery chemistry survives comfortably or fails before the mission ends purely as a function of depth-of-discharge (battery sizing), which is exactly why real mission design spends so much effort on power budget margin analysis rather than picking a battery and hoping.

**JA**
1. すべての簡略化仮定を明示する（本レポートおよびコードのdocstringで一貫して行っている）限り、公開データシートと標準的な公開文献のみを用いて、実用的な精度を持つシステムレベルのEPSシミュレーションを構築できる — 独自データは不要である。
2. 最も価値のあったバグは*統合*の境界で発見された（各セッション単体のテストはすべて通過していたが、充電のバグは複数周回を連結して初めて表面化した）。これは実際のEPS検証の実務とも一致する：サブシステムレベルのテストは必要だが十分ではなく、システムレベル・長時間のテストでしか検出できない種類の誤りが存在する。
3. 単独で見ると直感に反するように見える工学的トレードオフ（MPPTのステップ幅を小さくすると性能が悪化する現象）も、入力がどれだけ頻繁に変化するかという完全な動的文脈を考慮すれば理にかなっている — 静的なベンチマークだけでパラメータを調整することへの戒めとなる。
4. 本プロジェクトの6つのセッションは、実際のCubeSat EPSが予備設計の段階でどのように分解されるかに直接対応している：電源（太陽電池）→蓄電（バッテリー）→電力追従（MPPT）→分配・保護（PDU）→軌道上のデューティサイクル→長期的な寿命、という構造である。コードそのものだけでなく、この構造自体が転用可能な知見である。
5. 「これは2〜3年生き延びられるか？」という問いに単一の答えはない — すべてはマージン次第である。*同じ*電池化学系であっても、放電深度（バッテリーのサイジング）という要因だけで、問題なく生き延びるか、ミッション終了前に故障するかが決まる。これこそが、実際のミッション設計において、電池を選んで祈るのではなく、電力収支のマージン解析にこれほど多くの労力が費やされる理由である。

---

## 5. Real-World Applications / 実用への応用

**EN**
- **Datasheet-driven parameter extraction (Session 1):** the same Villalva-style translation method used here is standard practice at companies building CubeSat solar panels and EPS boards (e.g., ISIS, GomSpace/NanoAvionics-class suppliers) when qualifying a cell batch or predicting on-orbit array performance from vendor datasheets alone.
- **Power budget margin analysis (Session 4-5):** running nominal *and* worst-case (low beta angle, degraded array, low starting SoC) scenarios, as done here, mirrors the Phase A/B power budget margin analysis used in real mission design reviews, sizing is driven by the worst case the mission must survive, not the average case.
- **Load prioritization / shedding (Session 4):** the priority-based shedding logic mirrors real spacecraft Fault Detection, Isolation and Recovery (FDIR) behavior, where OBC/critical bus survival is protected above all other subsystems under a power anomaly.
- **MPPT algorithm choice (Session 3):** the P&O vs. Incremental Conductance trade-offs shown here are exactly the considerations that go into selecting/tuning firmware for a real EPS board's power tracking loop.
- **Orbit-driven sizing (Session 5):** beta-angle-dependent eclipse fraction is the standard first input to size both the solar array (worst-case low-beta orbit) and the battery (worst-case eclipse duration + depth-of-discharge limits for cycle life) in a real CubeSat mission.
- **Serviceable vs. unserviceable design margins (Session 6):** the choice to periodically replace batteries (feasible on crewed or serviceable platforms) versus designing for an entire unserviced mission life (CubeSats, deep-space probes) is a first-order architecture decision in real programs, directly driving how conservatively the battery is sized and how much DoD margin is budgeted.

**JA**
- **データシートに基づくパラメータ抽出（セッション1）：** ここで用いたVillalva型の変換法は、CubeSat用太陽電池パネルやEPSボードを製造する企業（例：ISIS、GomSpace/NanoAvionicsクラスのサプライヤー）が、セルロットの認定や、ベンダーのデータシートのみから軌道上でのアレイ性能を予測する際に用いる標準的な手法である。
- **電力収支マージン解析（セッション4・5）：** 本プロジェクトのように、通常シナリオと*最悪ケース*（低ベータ角、劣化したアレイ、低い初期SoC）の両方をシミュレートすることは、実際のミッション設計レビューにおけるPhase A/Bの電力収支マージン解析を模したものである — サイジングは平均的なケースではなく、ミッションが生き延びなければならない最悪ケースによって決定される。
- **負荷優先度・遮断（セッション4）：** 優先度に基づく負荷遮断ロジックは、実際の宇宙機における故障検知・分離・復旧（FDIR: Fault Detection, Isolation and Recovery）の挙動を模している。電力異常時には、他のすべてのサブシステムよりもOBC／クリティカルバスの生存が最優先で保護される。
- **MPPTアルゴリズムの選定（セッション3）：** ここで示したP&Oと電導度増分法のトレードオフは、実際のEPSボードにおける電力追従ループのファームウェアを選定・調整する際に考慮すべき事項そのものである。
- **軌道に基づくサイジング（セッション5）：** ベータ角に依存する食分率は、実際のCubeSatミッションにおいて、太陽電池アレイ（最悪ケースの低ベータ軌道）とバッテリー（最悪ケースの食時間＋サイクル寿命のための放電深度制限）の両方をサイジングする際の標準的な最初の入力値である。
- **保守可能／不可能な設計マージン（セッション6）：** バッテリーを定期的に交換する（有人または保守可能なプラットフォームでは実現可能）か、保守なしでミッション全期間をカバーできるよう設計する（CubeSatや深宇宙探査機）かという選択は、実際のプログラムにおける一次的なアーキテクチャ決定であり、バッテリーをどれだけ保守的にサイジングし、どれだけのDoDマージンを確保するかを直接左右する。

---

## 6. Limitations & Future Work / 制限事項と今後の課題

**EN**
- No penumbra modeling; eclipse is a hard on/off transition (real transition takes seconds, negligible for power budgeting but not for attitude/thermal work).
- Beta angle is treated as constant; in reality it drifts over weeks due to orbital precession and Earth's motion around the Sun.
- The array is assumed ideally Sun-pointed whenever sunlit in Sessions 1-5; Session 6's 5-panel ship relaxes this with a spin-attitude model, but attitude and orbital eclipse timing are still not 3D-coupled (a real mission would combine an orbit propagator and an attitude propagator in a shared inertial frame).
- ~~No battery aging or solar cell degradation~~ — **addressed in Session 6** (cycle + calendar battery aging, LEO radiation-driven array degradation, both calibrated to published sources). Remaining gaps: internal-resistance growth with aging is a qualitative approximation (`R0 ∝ 1/SoH`), not from a quantitative published law; calendar aging uses a single room-temperature (25°C) rate with no thermal-environment coupling; only the battery is modeled as serviceable, not the array.
- No thermal model: cell/battery temperatures are fixed assumptions, not derived from a spacecraft thermal balance.
- The DC-DC converter is modeled only as a steady-state efficiency, not switching dynamics.
- The battery OCV(SoC) curve is phenomenological, not lab-measured, still the single biggest fidelity gap in the core electrical model.

**JA**
- ペナンブラ（半影）はモデル化しておらず、食は完全なオン・オフの切り替えとして扱っている（実際の遷移は数秒程度で、電力収支上は無視できるが、姿勢・熱設計では無視できない）。
- ベータ角は一定として扱っているが、実際には軌道の歳差運動と地球の公転により数週間かけて変動する。
- セッション1〜5では、日照時にはアレイが常に理想的に太陽を指向していると仮定している。セッション6の5枚パネルの宇宙船ではスピン姿勢モデルによりこれを緩和しているが、姿勢と軌道上の食のタイミングはまだ3次元的に結合されていない（実際のミッションでは、軌道伝播モデルと姿勢伝播モデルを共通の慣性系で結合する必要がある）。
- ~~バッテリーの経年劣化や太陽電池の劣化は未モデル化~~ — **セッション6で対応済み**（サイクル劣化とカレンダー劣化の両方を含むバッテリー劣化、LEOにおける放射線によるアレイ劣化。いずれも公開文献に基づいて較正）。残る課題：経年劣化に伴う内部抵抗の増加は定性的な近似（`R0 ∝ 1/SoH`）であり、定量的な公開法則に基づくものではない。カレンダー劣化は室温（25°C）における単一のレートを使用しており、熱環境との結合はない。保守可能としてモデル化しているのはバッテリーのみで、アレイは対象外である。
- 熱モデルはなく、セル・バッテリーの温度は宇宙機の熱収支から導出されたものではなく、固定の仮定値である。
- DC-DCコンバータは定常状態の効率としてのみモデル化しており、スイッチングダイナミクスは含まない。
- バッテリーのOCV(SoC)カーブは現象論的なものであり、実測データに基づくものではない — 中核となる電気モデルにおいて依然として最も大きな精度上のギャップである。

---

## 7. References / 参考文献

1. Villalva, M.G., Gazoli, J.R., Ruppert Filho, E. (2009). "Comprehensive Approach to Modeling and Simulation of Photovoltaic Arrays." *IEEE Transactions on Power Electronics*, 24(5), 1198–1208. DOI: 10.1109/TPEL.2009.2013862.
2. De Soto, W., Klein, S.A., Beckman, W.A. (2006). "Improvement and Validation of a Model for Photovoltaic Array Performance." *Solar Energy*, 80(1), 78–88. DOI: 10.1016/j.solener.2005.06.010.
3. Esram, T., Chapman, P.L. (2007). "Comparison of Photovoltaic Array Maximum Power Point Tracking Techniques." *IEEE Transactions on Energy Conversion*, 22(2), 439–449. DOI: 10.1109/TEC.2006.874230.
4. Wertz, J.R., Larson, W.J. (Eds.) (1999). *Space Mission Analysis and Design*, 3rd ed. Space Technology Library, Vol. 8. Microcosm Press / Kluwer Academic Publishers.
5. AZUR SPACE Solar Power GmbH. *3G30A Advanced Solar Cell* datasheet (0003401-01-01_DB_3G30A). Triple-junction GaAs space solar cell, BOL electrical parameters.
6. Panasonic (Sanyo). *NCR18650B* Li-ion cell datasheet. Capacity, charge/discharge voltage, and CC-CV charge profile specifications.
7. Xu, B. (2022). "Dynamic Valuation of Battery Lifetime." *IEEE Transactions on Power Systems* (also available as arXiv:2011.08425 [math.OC]). Source of the depth-of-discharge cycle-aging stress function used in Session 6.
8. Keil, P., Schuster, S.F., Wilhelm, J., Travi, J., Hauser, A., Karl, R.C., Jossen, A. (2016). "Calendar Aging of Lithium-Ion Batteries: I. Impact of the Graphite Anode on Capacity Fade." *Journal of The Electrochemical Society*, 163(9), A1872–A1880. DOI: 10.1149/2.0411609jes.
9. Kenzhegarayeva, A., Alipbayev, K., Zhauyt, A. (2025). "Degradation Modeling and Telemetry-Based Analysis of Solar Cells in LEO for Nano- and Pico-Satellites." *Applied Sciences*, 15(16), 9208. DOI: 10.3390/app15169208.

---

## 8. Repository Structure / リポジトリ構成

See `README.md` for the full technical structure, how to run each `tests/validate_*.py` script, and the roadmap checklist. In short: `src/` holds one model module per session (`solar_cell.py`, `battery.py`, `mppt.py`, `power_bus.py`, `orbit.py`, plus Session 6's `aging.py` and `spacecraft.py`); `tests/` holds the matching validation/plotting script for each; `outputs/` holds the generated plots referenced throughout this report.

詳細な技術構成、各 `tests/validate_*.py` スクリプトの実行方法、ロードマップのチェックリストについては `README.md` を参照のこと。概要としては、`src/` に各セッションに対応するモデルモジュール（`solar_cell.py`、`battery.py`、`mppt.py`、`power_bus.py`、`orbit.py`、およびセッション6の `aging.py`、`spacecraft.py`）があり、`tests/` に対応する検証・プロットスクリプトがあり、`outputs/` に本レポートで参照している生成済みプロットが格納されている。
