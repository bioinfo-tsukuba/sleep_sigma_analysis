

### 論文イントロ (箇条書き形式)
- 睡眠はさまざまな時間スケールの現象が階層的に伴った状態である

    - 覚醒、ノンレム、レム睡眠といった分スケールの状態
    - マウスにおいては秒スケールの状態遷移やそれに伴う同スケールの神経活動変化など
    - NREM睡眠時のEEG slow oscillationやスピンドル生成のための数十 ~ 数百ミリ秒スケールのあらゆる脳領域での神経活動など (hasegawa 2022; roy 2024)
    - さらに、近年、マウスノンレム睡眠やヒトN2/N3睡眠においてEEG sigma パワーがおよそ50秒の周期で変動することが報告されており、infraslow sigma oscillationと呼ばれている (lecci 2017)
	- このように、ノンレム睡眠時には特にさまざまな時間スケールの現象が織り合わさっている

- slow oscillationはsynaptic homeostasisやmemory consolidation、さらに睡眠圧と関連するslow wave activityへの生理的重要性は古くから研究されている (gulati; many paper of tononi & cireli)

- その一方でinfraslow oscillationの特徴や機能は研究がようやく進んできた。

    - 特徴面: σパワーの変化はさまざまな生理的活動とphase-lockされている

	    - pupil diameter (Manuel CD 2025)
        - heart rate (Lecci 2017; osorio-forero 2021; Manuel CD 2025)
        - neuronal activity (osorio-forero 2024; Kjaerby 2022; many others)

	- 機能面: infraslow σ oscillationのパターンはarousabilityと関連する

        - σパワーoscillationのascending phaseはarousabilityが低く、descending phaseはarousabilityが高い (lecci 2017)
        - σパワーが強い状態が続くとREM睡眠に移行する (Kjaerby 2022; osorio-forero 2024)
        - LC noradrenergic neuron操作によるσパワーのfluctuationのmanipulationにより睡眠が変わる
            - NREM睡眠中のLC neuron活動の ascending phaseにおける抑制は覚醒を減少させ、descending phaseでの活性化は覚醒を増加させる (osorio-forero 2021; 要確認)

	- このようにNREM睡眠中におけるσパワーの時間的組織化は「約50秒周期での生理的ななんらかの機能」のような潜在的な現象を反映していると概念的に考えられる

	    - (`なんらか`とした含み) arousabilityそのものは別に50秒周期である必要もないので、arousabilityと関連すると報告されたのは、単に現象としてそう観察されたってだけで機能を反映しているとは考えていない。また、LCを操作した時に睡眠が変わったのも、LCを操作しているためであって50周期そのものをdisruptしているわけではない。

- しかし、そのような潜在的な現象を解明することは非常に困難である。

- それらを反映すると考えられる一つの指標であるNREM睡眠中におけるσパワーの時系列解析および実験との組み合わせがその意義を記述する上で重要になる可能性がある。

    - しかし、ここでいくつか問題が考えられる。

        - まず、knowledge gapとして、これまではNREM睡眠中の時間構造は部分的な解析にとどまっている。また生物学的グループ間でのinfraslow fluctuationの比較も限定的。
            - 主にフーリエ変換を用いた周波数解析による周期性の同定や
            - バンドパスフィルタ + ヒルベルト変換 + 瞬時位相 解析により「σパワーの時間的に組織化された構造」 (i.e., どこがpeakでどこがtroughかみたいな) は解析されているものの、それはNREM睡眠が終わる手前などの局所時間窓で行われており、NREM睡眠 bout 全体でどうなっているかは注目されていない
                - そもそも上記二つは周期性を前提とした解析のため、時間的に組織化されているようなσパワーについて、おそらくbout全体の時間構造解析には向いていない?
            - ヒト健常者の年齢二群間でσ power fluctuationのピーク周波数と強度が比較されており、差はなかったという報告があるが（Champetier, 2023）、それだけだと時間構造の違いを見逃している可能性がある

	    - 次にconceptual gapとして、どの手法が何をどの程度の信頼性を持って解析しているのかが曖昧なまま研究が行われてきている（これは主張が強すぎ？）
            - 例えばこれまでσパワーを移動平均やバンドパスフィルタによる平滑化で前処理する方法が適用されたが、これらが何を抽出しているのか（σパワーの強度変化をなめらかにしたものなのはわかる、だがそれは何？発生確率と相関するもの？時間構造の潜在パターン？）が明確化されずに解析されてきた
            - まあそもそもの目的が「傾向を見る」だけにとどまってるからいいじゃんという話であったとしてもそれと、その傾向がどれだけ正しく見積もられているのかという話とはまた別になる
            - 解釈性も薄れる
            - ここはちょっと言いたいことがまだまとまっていない、補強したい
        
        - 最後に、technical gapとして、そのようなことに対処できるような環境が整っていない
            - 例えば、時間構造の潜在パターンに依存するσパワー観測モデルに従って生成されるベンチマークデータなどがあれば、「どの手法 = この手法」が「何 = 時間構造の潜在パターン」を「どの程度 = xx %の精度で」推定できる
            - ここで推定されたものを見ることで、観察されたσパワー系列を「規定するような潜在パターン」を解析しているという解釈性も付与できる
                - ここで注意なのが、σパワー系列を「規定するような潜在パターン」がなんらかの生物学的機能を意味しているわけではない

- そこで本研究では
    - マルコフ連鎖による4状態系列作成、スプライン補間を用いた系列間平滑化による潜在パターン作成、そして中央値と標準偏差が潜在パターンに依存する対数正規分布に従うσ power fluctuationを生成するモデルを作成した。
    - マウスNREM睡眠およびヒトN2睡眠の周波数特性と時系列ユークリッド空間と最も近くなるようなσパワー系列を生成するためのモデルパラメータをそれぞれ決定した。
    - 生成されたσ power fluctuationから潜在パターンのヒルベルト位相（rise/peak/fall/trough）を推定するための方法を体系的に探索し、従来（目的は違えど）解析に用いられてきたバンドパスフィルタや移動平均平滑化よりもLoess平滑化の方が推定精度が高いことを明らかにした。
        - マウスでは4状態マクロF1が平均で0.73、ヒトだと0.53
        - めちゃくちゃ高いわけではないので今後推定手法を改良する余地は大いにある、イントロで言うことじゃない
- 結果として、
    - 同定された潜在パターンのヒルベルト位相を推定するためのパラメータを実データに適用したところ、ヒトおよびマウスの両方でpeakの持続時間が睡眠の前半から後半になるにつれ増加し、troughの時間が減少した。
    - ヒトにおいてPeakやtroughの時間変化はAge依存的で、若いほど時間変化が大きかった。
    - 最後に重要なこととして、シミュレーションにおいてマルコフ連鎖におけるpeakやtroughの遷移確率をAge、Time依存的に変化させたところ、片方単独ではなく、両方変えないと、PeakとTroughのdurationに対する観測されたAgeの推定効果量を再現できなかった。
        - 解析手法依存的なアーチファクトじゃないことを強調したい。
    - 以上から、従来焦点が当てられてきた、NREM睡眠の終わりだけでなくbout全体において、σパワー生成を規定するパターンに変化が起きていること、そこにAgeの効果も関与している可能性があることがわかった。さらに、シミュレーションデータを用いた検証から解析結果の妥当性（アーチファクトかそうではないか）も検証できるため、結果の信頼性も同時に主張できるフレームワークを確立した。



# gpt5.2pro 用 指示書き

以下をそのまま gpt5.2pro に渡してください。
（構成："私がさっき送った箇条書きイントロ" + 下記指示書き）

---

あなたは睡眠EEG（NREM中のsigma powerのinfraslow変動）を扱う論文のイントロを、私が提示した箇条書き内容を元に、**通常の論文イントロ（段落形式）**として書き直してください。

文章は英語論文を意識したロジックで、出力は日本語とします（日本語として自然で、論文イントロとして読める文体）。

「本研究の意義が最大化される構造」にしてください。厳しめの査読者を想定し、主張が過剰にならないように注意してください。

---

## 必須のトーン・用語制約

* **本文では “dynamics” という語を使わない。**
* **“oscillation” は序盤以外では使わない。**

  * 既存研究を紹介する最初の部分でのみ「so-called infraslow sigma oscillation」として一度だけ使用可。
  * それ以降は **sigma power fluctuation / infraslow fluctuation / temporal organization** に統一する。
* 本研究は周期性を前提としない。

  * 「約50秒周期」は既報の事実として触れてよいが、本論文の中心概念にはしない。

---

## 論理上の注意点

* 「50秒周期の機能がある」とは主張しない。

  * arousabilityやLC操作との関連は事実として紹介する。
  * しかし、周期性そのものが機能であるとは書かない。

* ヒルベルト解析の位置づけを明確にすること。

  * 瞬時位相が生理的意味を持つと主張しているわけではない。
  * **構造のモチーフ（rise / peak / fall / trough）を定義し、離散特徴量として比較・推定精度評価を可能にするための便宜的手段**として導入している。
  * 「周期性を仮定しているのでは？」という疑義が生じないように、短く予防線を張る。
  * ただし説明が長くなりすぎないこと。

---

## 必須の構成（5〜7段落）

### 1段落目

睡眠は階層的な時間スケールを持つという導入。
ただし総論を長くしすぎず、早めにNREMとsigma fluctuationへ焦点を寄せる。

### 2段落目

NREMにおける既知の現象（slow oscillation、spindle、sigmaなど）とその生理的重要性。

### 3段落目

近年報告された「so-called infraslow sigma oscillation」の紹介。

* pupil, heart rate, neuronal activityとの関連
* arousabilityやREM移行との関連

ただし、周期そのものが機能とは書かない。

### 4段落目（核心）

本論文が狙う中心問題を1文で提示する。
例：
NREM bout全体にわたるsigma power fluctuationの時間構造を、周期性を仮定せずに推定・比較する枠組みが欠けている。

### 5段落目

既存解析の限界を整理する（強すぎない表現で）。

* 周波数解析やバンドパス＋ヒルベルトは局所窓に偏りやすい
* 手法ごとに暗黙の前提が異なり、研究間比較や妥当性評価が難しい
* 周波数・強度のみの比較では時間構造差を見逃す可能性（例：Champetier 2023）

### 6段落目

本研究のアプローチを提示。

* 生成モデル
* ベンチマークデータ
* 推定法の体系的探索
* 実データ適用

方法論の貢献 → 生物学的発見の順で提示する。

### 最終段落

この枠組みが、解析結果の妥当性（アーチファクトではないこと）を同時に検証できる点を強調して締める。

---

## 査読者対策の表現指針

* 「曖昧なまま研究が行われてきた」などの強い否定表現は避ける。

  * 代わりに

    * 「手法間で推定対象が暗黙に異なる可能性」
    * 「解析パイプラインが統一されておらず比較が困難」
      などの表現を用いる。

* F1スコアなどの具体値はイントロでは基本的に出さない。

* 潜在パターン＝生物学的機能とは書かない。

  * あくまで「観測系列を規定する時間構造のモチーフ」として扱う。

---

## 出力形式

* 箇条書きは禁止。必ず段落形式。
* 引用は (Lecci et al., 2017) のような簡易形式で可。
* 最後の段落は「本研究では…」で始め、貢献が一息で理解できる形でまとめる。


## 出力結果 + ちょっと修正

睡眠は、覚醒・ノンレム・レムといった分スケールの状態に加え、（少なくともマウスでは）秒スケールの状態遷移やそれに伴う神経活動の変化、さらに数十〜数百ミリ秒の範囲で生じる広範な脳領域の神経活動や皮質EEGまで、複数の時間スケールが階層的に重なり合う状態である。このような階層性は、とりわけノンレム睡眠のEEGにおいて顕著であり、複数の周波数帯域にまたがる活動が多様な生理機能と関連づけられてきた (Hasegawa et al., 2022; Roy et al., 2024)。

ノンレム睡眠中のEEGについては、0.5--4 Hz 帯域 (delta帯域) の 機能や役割が中心的に研究され、シナプス恒常性や記憶固定、睡眠圧と関連する徐波活動などとの関係が議論されている (Tononi and Cirelli; Gulati et al.)。また、10--15 Hz 帯域 (sigma帯域) でピークを持つ spindle の生成に関わる回路機構や、電気生理学的な生成制御機構も示されている。このようにノンレム睡眠の内部には複数の時間幅にわたる現象が豊富である。

この文脈で近年、マウスのノンレム睡眠およびヒトのN2/N3睡眠において、EEG sigmaパワーが約50秒の時間幅で増減することが報告され、 so-called infraslow sigma oscillation と呼ばれている (Lecci et al., 2017)。この sigma power fluctuation は、瞳孔径 (Manuel et al., 2025)、心拍数 (Lecci et al., 2017; Osorio-Forero et al., 2021; Manuel et al., 2025)、神経活動 (Kjaerby et al., 2022; Osorio-Forero et al., 2024) とphase-lockしていることが示されている。さらに、sigmaパワー変化と arousability の対応 (Lecci et al., 2017) や、sigmaパワーが強い状態の持続とREM睡眠移行の関連 (Kjaerby et al., 2022; Osorio-Forero et al., 2024)、青斑核（LC）ノルアドレナリン神経の操作が sigma power fluctuation や微小覚醒に影響し得ること (Osorio-Forero et al., 2021) も報告されている。ただし、これらの知見は「約50秒」という時間幅そのものが脳内の機能単位であることを必ずしも意味するわけではない。むしろ、sigmaパワーの増減パターンが瞳孔径・心拍・神経活動など複数の生理応答ないしは潜在的な生理過程と結びつき得ることを示している、と解釈するのが適切である。したがって、sigmaパワー変動がノンレム睡眠bout内でどのような時間構造を持つのかを、周期性を仮定せずに推定し、個体差・群差・bout内での時間依存性として比較できる形で定量化することが重要になる。

しかし現状では、このような比較を可能にする統一的な枠組みは限定的である。背景として、既存の解析にはいくつかの実務上の制約がある。第一に、周波数解析は infraslow 成分の存在や代表周波数を要約するのに有用である一方、ノンレム睡眠bout全体の中で時間構造がどのように推移するかを直接には記述しにくい。第二に、バンドパス処理とヒルベルト変換に基づく解析は構造を位相として表現できる利点があるものの、平滑化の強さや帯域設定、解析窓の取り方によって推定対象が変わり得るため、研究間で同一の構造を比較しているのかが自明でない場合がある。第三に、群間比較がピーク周波数や平均強度といった要約指標にとどまると、時間構造の差異を見逃す可能性がある。実際、ヒト健常者の年齢二群間で sigma power fluctuation のピーク周波数と強度に差がないとする報告もあり (Champetier et al., 2023)、こうした指標だけでは時間構造の違いを十分に検出できない可能性が残る。

そこで本研究では、sigma power fluctuation を観測系列とみなし、それを規定し得る滑らかな潜在時間構造を rise / peak / fall / trough といった典型的な Phase モチーフとして定義し、それらを推定することで個体差・群差・bout内で比較可能な離散特徴量として扱う枠組みを提案する。さらに、このモチーフ構造を明示的に含む生成モデルを構築し、推定対象の明示化、推定精度、および推定手法の妥当性をベンチマーク上で定量的に評価できる環境を整備した。なお本研究における Phase モチーフ推定のために用いたヒルベルト変換は、瞬時位相に生理的意味を付与するためではなく、推定平滑化系列からモチーフを一貫した規則で抽出し、推定精度を評価するための計算上の手段および比較可能な特徴量として用いた（したがって周期性を仮定しない）。

本研究では、ベンチマークデータに基づき sigma power fluctuation の潜在時間構造を推定するフレームワークを検討し、その知見を実データへ適用した。その結果、ヒトおよびマウスの双方において、ノンレム睡眠boutの前半から後半にかけて peak の持続時間が増加し trough が短縮する傾向が観察されることを示した。さらにヒトでは、この時間変化が年齢に依存し得ることを示した。加えて、潜在系列の遷移確率を年齢・時間依存的に変化させたシミュレーションにより、観測された年齢効果量の再現に必要な条件を検証し、解析パイプライン由来のアーチファクトではないことを同時に点検できる枠組みを提示した。これらの結果は、ノンレム睡眠中の sigma power fluctuation の生成を規定する可能性のある潜在的な時間構造を bout全体にわたり比較可能な形で推定し、その妥当性をベンチマークにより検証するための計算論的基盤を提供する。


### 英語版

Sleep is a hierarchical state in which multiple temporal scales coexist, ranging from minute-scale states such as wakefulness, non-rapid eye movement (NREM) sleep, and rapid eye movement (REM) sleep, to second-scale state transitions and associated changes in neuronal activity, and further to widespread neuronal and cortical EEG activities occurring on the order of tens to hundreds of milliseconds. This hierarchical organization is particularly evident in NREM sleep EEG, where activity across multiple frequency bands has been associated with diverse physiological functions. Within NREM sleep EEG, the functions of activity in the 0.5–4 Hz band (delta band) have been extensively investigated, and their relationships to synaptic homeostasis, memory consolidation, and sleep pressure have been widely discussed (Tononi and Cirelli; Gulati et al.). In addition, the circuit mechanisms underlying the generation of spindles, which peak in the 10–15 Hz range (sigma band), as well as their electrophysiological control mechanisms, have been characterized. Thus, NREM sleep encompasses a rich set of phenomena spanning multiple temporal scales.

In this context, it has recently been reported that EEG sigma power fluctuates over a time scale of approximately 50 seconds during mouse NREM sleep and human N2/N3 sleep, a phenomenon referred to as the so-called infraslow sigma oscillation (Lecci et al., 2017). This sigma power fluctuation has been shown to phase-lock with pupil diameter (Manuel et al., 2025), heart rate (Lecci et al., 2017; Osorio-Forero et al., 2021; Manuel et al., 2025), and neuronal activity (Kjaerby et al., 2022; Osorio-Forero et al., 2024). Furthermore, associations have been reported between sigma power changes and arousability (Lecci et al., 2017), between sustained high sigma power states and transitions to REM sleep (Kjaerby et al., 2022; Osorio-Forero et al., 2024), and between manipulations of locus coeruleus (LC) noradrenergic neurons and changes in sigma power fluctuation and microarousals (Osorio-Forero et al., 2021). Importantly, however, these findings do not necessarily imply that the ~50-second time scale itself constitutes a functional unit in the brain. Rather, they indicate that patterns of sigma power increase and decrease can be associated with multiple physiological responses and potentially underlying physiological processes. Therefore, it is important to quantify how sigma power fluctuation is temporally organized within NREM sleep bouts, without assuming periodicity, in a manner that enables comparison across individuals, groups, and within-bout time progression.

At present, however, a unified framework that enables such comparisons remains limited. Several practical constraints characterize existing analytical approaches. First, frequency-domain analyses are useful for summarizing the presence of infraslow components and their representative frequencies, but they do not directly describe how temporal structure evolves across an entire NREM sleep bout. Second, analyses based on band-pass filtering and the Hilbert transform offer the advantage of representing structure in terms of phase; however, the target of estimation can vary depending on smoothing strength, band selection, and analysis window, making it unclear whether studies are in fact comparing equivalent structures. Third, when group comparisons rely primarily on summary measures such as peak frequency or mean power, differences in temporal structure may go undetected. Indeed, a study reported no difference in peak frequency or power of sigma power fluctuation between two age groups of healthy human participants (Champetier et al., 2023), suggesting that such summary indices may be insufficient to capture differences in temporal organization.

In the present study, we treated sigma power fluctuation as an observed time series and defined a smooth latent temporal structure in terms of canonical motifs—rise, peak, fall, and trough—so that these motifs could be estimated and compared as discrete features across individuals, groups, and within-bout progression. We constructed a generative model that explicitly incorporates this motif structure, enabling quantitative benchmarking of estimation accuracy and methodological validity using simulated data. The Hilbert transform was used solely as a computational tool to extract motifs from smoothed time series according to consistent rules, without attributing physiological meaning to instantaneous phase; thus, periodicity was not assumed.

We then applied the resulting procedure to observed data and found that, in both humans and mice, peak duration increased whereas trough duration decreased from the beginning to the end of NREM sleep bouts. In humans, these within-bout temporal changes further exhibited age dependence. Finally, simulations in which transition probabilities were systematically varied showed that reproducing the observed age-related effect sizes required age- and time-dependent modulation of transition probabilities associated with both peak and trough states, serving as an internal consistency check on the robustness of the interpretation. Together, these results provide a computational framework for estimating and validating temporal organization underlying sigma power fluctuation across entire NREM sleep bouts.




# Paper title, abstract, and discussion template

## Paper title (candidates)

1. **Estimating phase motifs reveals age- and time-dependent reorganization of infraslow sigma-power fluctuations during NREM sleep**
2. **A phase-motif framework for quantifying infraslow sigma-power dynamics across NREM sleep bouts in mice and humans**
3. **Discrete phase motifs uncover within-bout and age-dependent modulation of infraslow sigma-power structure in human N2 sleep**
4. **From spectra to structure: phase-motif estimation and simulation-based validation of infraslow sigma fluctuations**
5. **Phase-motif estimation with simulation-grounded validation quantifies infraslow sigma dynamics across sleep-bout progression**

(Short, general option: **“Phase motifs quantify infraslow sigma dynamics across NREM sleep bouts”**.)

---

## Paper abstract (draft)

Sleep EEG contains nested temporal organization spanning seconds to minutes. Infraslow fluctuations of sigma-band power (~10–15 Hz) during NREM sleep have been reported in mice and humans and have been linked to arousability and autonomic/neuromodulatory signatures, yet the temporal organization of these fluctuations across sleep bouts remains difficult to quantify without assuming strict periodicity. Here we introduce a phase-motif framework that treats sigma-power fluctuations as an observed time series generated from an underlying latent modulation, and defines latent temporal structure as canonical phase motifs (Rise, Peak, Fall, Trough) extracted from a smoothed time series using the Hilbert transform as a computational tool rather than as evidence of a physiological oscillator.

We developed a generative model that produces quasi-cyclic sigma-power dynamics via an ordered four-state Markov scaffold with state-specific dwell times and a log-normal observation model, and tuned model parameters by Bayesian optimization to match observed infraslow spectral properties. Using simulated data with known latent structure, we benchmarked multiple phase-extraction pipelines and found that loess smoothing followed by Hilbert-phase discretization most accurately recovered motif labels and continuous phase trajectories. We then quantified motif-dependent amplitude, occupancy (duration, event rate, proportion), and transition structure in both observed and simulated data.

Applying this framework to mouse NREM sleep and human N2 sleep, we found that motif properties were broadly conserved between observed and simulated data, with strongest agreement in motif-dependent amplitude ordering and transition structure. Across bout progression, Peak duration increased while Trough duration decreased from onset to offset in both species. In humans, these within-bout changes exhibited age dependence, yielding opposite-sign coefficients for Peak versus Trough in mixed-effects models. To test whether this sign opposition could arise from analytical artifacts, we performed Monte Carlo simulations imposing age/time/interaction perturbations selectively on Peak and/or Trough transition probabilities and evaluated whether real-data coefficients overlapped the simulated coefficient distributions. Real-data age coefficients overlapped simulations primarily when both Peak and Trough were perturbed, whereas time and interaction effects could overlap under Peak-only perturbations; results were qualitatively unchanged without trough-filling correction. Together, these findings provide a validated computational framework for comparing infraslow sigma temporal structure across individuals, groups, and bout progression, and suggest phase-specific biological modulation of sigma dynamics that cannot be explained by single-state perturbations alone.

---

## Discussion template (outline with placeholders)

### 1. Summary of main contributions

* **Framework:** Phase-motif estimation to quantify latent temporal structure of infraslow sigma-power fluctuations without assuming periodicity.
* **Validation:** Simulation + Bayesian optimization + ground-truth benchmarking to validate motif estimation.
* **Cross-species finding:** Conserved bout-progression pattern (Peak duration increases; Trough duration decreases toward bout end) in mouse NREM and human N2.
* **Human age dependence:** Age-dependent modulation of within-bout structure, including opposite-sign Peak vs Trough effects in GLMM.
* **Artifact control:** Monte Carlo perturbation study indicates observed age effects are unlikely to be generated solely by the analytical pipeline.

### 2. Interpretation: what the phase motifs capture biologically

* Motifs as **computational descriptors** of smoothed sigma-power structure (not proof of an intrinsic oscillator).
* Candidate physiological correlates:

  * spindle propensity / thalamocortical excitability,
  * arousal threshold and microarousal susceptibility,
  * neuromodulatory tone (e.g., LC-related signatures),
  * coupling to autonomic variables (pupil, HR).

### 3. Bout-progression effects shared across species

* Restate observation (Peak↑, Trough↓ across bout time bins).
* Mechanistic interpretations to discuss:

  * systematic changes in NREM microarchitecture across bout progression,
  * coordination with upcoming transitions (NREM→REM or wake),
  * potential functional role of alternating high/low sigma phases.

### 4. Human age dependence and implications

* Describe how within-bout effects change with age and what “opposite-sign” implies.
* Potential mechanisms:

  * age-related changes in spindle generation circuitry,
  * altered neuromodulatory/arousal systems,
  * fragmentation and N2 stability changes with age.
* Emphasize distinction: minimal age effects on spectral summaries vs clear age effects on **temporal structure**.

### 5. Why the artifact analysis matters (and what it suggests)

* Core empirical pattern to state:

  * **Age:** real-data coefficient location overlaps simulated distributions mainly under **dual-phase (Peak+Trough) perturbations**; single-phase perturbations tend to shift both estimated Peak and Trough coefficients in the same direction.
  * **Time/interaction:** overlap can occur under Peak-only perturbations.
  * **Robustness:** similar results without trough-filling.
* Interpretation:

  * sign-opposition is unlikely to be a trivial byproduct of phase estimation,
  * suggests coordinated modulation of transition dynamics linked to both Peak and Trough.

### 6. Methodological considerations and limitations

* Hilbert phase used as a computational device; smoothing choice and noise sensitivity (especially in human data).
* Trough-filling as pragmatic correction; note robustness check without it.
* Model mismatch focused in occupancy metrics (especially event rate): what features might be missing (nonstationarity, bout-edge effects, drift, heteroskedasticity).
* Simplifying assumptions of the generative scaffold (ordered four-state Markov; linear time dependence); alternatives (semi-Markov, hierarchical HMM, continuous latent processes).
* Multi-center heterogeneity and QC/anomaly detection considerations.

### 7. Future directions

* Extend motifs to other bands and cross-frequency interactions.
* Link motifs to physiology where available (pupil/HR/LC proxies) and to state-transition outcomes.
* Improve generative model (bout-edge priors, time-varying transitions beyond linear, subject-level random effects).
* Apply to clinical or pharmacological datasets.

### 8. Concluding paragraph (template)

* Re-state: a structure-aware framework for comparing infraslow sigma dynamics across bouts, species, and age.
* Close: results support phase-specific biological modulation beyond spectral summaries, and provide a validated basis for future mechanistic and translational studies.
