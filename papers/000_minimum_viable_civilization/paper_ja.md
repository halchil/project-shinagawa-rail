<!-- 自動生成: scripts/build_paper.py。編集は sections/ で行うこと -->

# 高度技術文明の自律持続可能性に関する統合的研究

**― エネルギー・物質・情報・人口の制約に基づく最小文明圏の数理モデル ―**

作業稿 0.1(査読前)

# 要旨

現代と同等以上の科学技術を維持しながら外部経済への依存を極小化した文明には、どれほどの人口・面積・エネルギー・物質が必要か。本研究はこの問いを、産業連関、設備更新、物質循環、労働、土地、水、排熱を結合した混合整数線形計画問題として定式化し、縮約モデル MVC-R1 により数値的に検討した。産業構造の係数は世界産業連関データベース(WIOD)の日本2014年表から、最小産業規模の手がかりは43か国の国際比較から得た。それ以外の技術パラメータの多くは仮定であり、探索範囲を与えて不確実性を伝播させた。

主な結果は次の通りである。(1) 規模に関する収穫一定だけを仮定すると最小人口はゼロに退化する。最小人口は産業の不可分性と固定的な知識労働によってのみ決まる。(2) 日本の2014年の消費水準($q=1$)を現代技術のまま閉鎖系で維持する場合、中央値パラメータでは労働制約により実行不可能であり、仮定範囲の標本のうち実行可能なものは1%にとどまった。(3) 消費を70%とすれば最小人口の中央値推定は8.6百万人、自動化・核融合・高度循環等を仮定した統合シナリオでは $q=1$ で4.5百万人となるが、仮定範囲の標本の10%は実行不可能で、残りの5–95%区間も0.7–26百万人と広い。(4) 生活水準という規範的な選択を除けば、統合シナリオで最も寄与の大きい不確実性は最小産業規模であり、これは既存統計から同定できない。(5) 43か国のうち電子・光学機器部門の国内供給率が80%に達した国は存在しない。(6) 循環率を高めても、散逸がある限り備蓄による自給は有限期間に限られ、長期定常には低品位資源からの補填か外部流入が必要である。

したがって本稿は特定の人口を「最小文明規模」として主張しない。得られたのは、成立条件の構造、支配的制約の順位、および次に測定すべき量である。

**キーワード**: 最小成立文明、産業連関分析、設備再生産、物質循環、混合整数計画、自律性

# 第1章 序論

## 1.1 研究背景

高度技術文明は、半導体、医薬品、工作機械、精製金属といった多数の財を同時に生産し、それらを作る設備自体も更新し続けることで維持される。都市や国家はその一部だけを担い、残りを交易に依存する。構想上の都市文明「シナガワレイル」は、核融合発電、自動化、高度循環、人工環境を組み合わせて外部依存を極小化しようとする。本稿はこの構想の是非を論じる前に、そもそもどのような条件なら成立し、どのような条件で成立しないのかを定量化する。

## 1.2 グローバル経済への依存

WIODに収録された43か国のうち人口データのある42か国では、国内総供給に占める輸入の割合は人口のおよそ-0.23乗で低下する(95%区間 -0.27〜-0.19、図1)。最も低い中国でも5.9%である。すなわち、観測される範囲に「外部依存ゼロ」の高度技術経済は存在しない。本研究の問いは観測の外挿を伴い、モデルなしには答えられない。

![図1 人口と輸入依存率の関係(43か国のうち42か国)](figures/fig16_import_vs_population.svg)

*図1 人口と輸入依存率の関係(43か国のうち42か国)*

## 1.3 高度技術文明の持続可能性

自給に見える状態には、備蓄の取り崩しによる一時的なものと、設備・人材・知識を再生産し続ける定常的なものがある。両者は短期間では区別できない。本稿は評価期間を1、10、50、100、500、1000年とし、両者を区別する。

## 1.4 研究目的

外部依存を制限した高度技術文明の成立に必要な人口、面積、エネルギー、物質の下限と、それらの間の代替関係を導く枠組みを構築し、縮約モデルで支配的制約を特定する。

## 1.5 研究課題

中心課題を12のResearch Question(RQ01–RQ12)に分解した。全文は `docs/research_questions.md` に、本稿での到達点は第13章の表に示す。

## 1.6 本研究の貢献

本稿の貢献は次の範囲に限られる。

1. 最小人口が正の値をとるための必要条件(不可分性)と、規模をいくら拡大しても超えられない臨界生活水準を、統合モデルの性質として示した。
2. 国別産業連関表から最小産業規模の経験的指標を構成し、その限界とともに最小人口の推定へ接続した。
3. 設備更新、低品位資源の回収、規模依存の排熱を、労働収支と同一の最適化問題に結合した。
4. データ、コード、設定、結果、図の対応を公開可能な形で追跡できるようにした。

個々の構成要素(産業連関、動学的投資、物質フロー分析、$\varepsilon$制約法)はいずれも既知の方法である。新規性は組合せと問いの設定にあると考えるが、全文を精査した先行研究がまだないため、この評価は暫定的である。

# 第2章 先行研究

81件の文献についてDOIの実在と書誌情報を照合し、うち43件は抄録を読んだ。全文を確認した文献はまだない。以下で内容に言及するのは抄録を確認した文献に限り、書誌のみを確認した文献は存在の紹介にとどめて「†」を付す。

## 2.1 都市代謝

都市代謝(urban metabolism)は都市への物質・エネルギーの流入出を扱う[L001; L002; L003]†。人口1000万人超の27都市の分析では、資源フローは都市科学のスケーリング則と概ね整合する[L004]。ただし都市は開放系であり、域内での再生産は問われない。

## 2.2 産業生態学

産業生態学[L005]†と産業共生は副産物の交換により資源投入を減らす。産業共生の類型と地理的近接の役割は文献[L014]に整理され、カルンボーの事例[L015; L016]†が知られる。世界の物質利用では、年約62 Gtの処理量に対し再生利用は約4 Gtにとどまる[L018]。金属は原理的には循環可能だが、製品設計、技術、分離の熱力学により完全な閉ループは不可能とされる[L021]。

## 2.3 産業連関分析

産業連関分析(input-output analysis)の理論[L007; L010]†と体系[L009]は確立している。環境拡張[L008]†、廃棄物への拡張[L013]†、多地域データベース[L011; L012]がある。災害時の能力制約[L038]と不稼働の伝播[L070]は本稿の連鎖停止解析の先行研究である。

## 2.4 閉鎖生態系

Biosphere 2では閉鎖後16か月で酸素濃度が約21%から14%へ低下し、原因は土壌有機物の微生物呼吸とされた[L023]。未計上のフローが系を破綻させうることを示す実例である。生命維持の分野では、人工光栽培の研究史[L027]、欧州のMELiSSA[L026; L076]†、再生系と補給を併用する国際宇宙ステーションの運用[L074]がある。

## 2.5 自律型経済圏

欧州の再生可能電力の自給可能性は、大陸・国の規模では成り立つが、人口密度の高い国未満の地域ではしばしば成り立たない[L067]。文明の複雑性を維持しうる国の定性的評価[L071]や、日照減少災害下の島嶼国の評価[L072]は本稿に最も近い問題設定である。後者は食料を確保できる島国でも、不可欠部品の製造能力が弱点になると指摘する。

## 2.6 複雑ネットワーク

ネットワークの頑健性[L034; L035]†とパーコレーション[L036]は接続性の喪失を扱う。産業連関の構造は部門ショックを集計変動へ伝える[L037]。東日本大震災では供給網の上流・下流に影響が波及し、翌年の実質GDP成長率を0.47ポイント低下させたと推定されている[L039]。

## 2.7 宇宙居住研究

他惑星での生存に必要な最小入植者数を、必要活動時間と利用可能時間の比較から110人と推定した研究がある[L031]。労働収支を用いる点で本稿と同型である。ただし目的は生存であり、半導体や工作機械を含む産業基盤の再生産を要求しない点で、本稿の推定値と直接比較できない。遺伝的に存続可能な人口の研究[L030]†も下限の種類が異なる。

## 2.8 既存研究の限界

抄録確認の範囲では、(i) 産業の最小規模、(ii) 設備を作る設備の更新、(iii) 物質散逸の補填、(iv) 土地・水・排熱を同時に課して人口の下限を求めた研究は見いだせなかった。ただし調査は網羅的でなく、存在しないことの証明ではない。

# 第3章 文明の定義とシステム境界

## 3.1 高度技術文明の定義

本稿の高度技術文明とは、基準年(2014年)の日本の産業部門に対応する機能集合 $\mathcal S$ を域内で維持し、かつ各機能を担う設備と人材を更新し続ける社会技術系をいう。機能の維持を制約として明示することで、人口ゼロという自明な解を排除する。

## 3.2 文明の構成要素

20のサブシステムを定義し、各々の入力、出力、エネルギー、面積、要員、設備寿命、依存関係、停止時の影響を `docs/subsystems.csv` に整理した。数値モデルでは、これらを産業21部門とエネルギー、物質、土地、水、排熱、人口の各モジュールへ対応づける。

![図2 文明の構成要素と主要な依存関係](figures/fig01_system.svg)

*図2 文明の構成要素と主要な依存関係*

## 3.3 自律性の定義

自律性(autonomy)を単一指標にまとめず、項目 $g$ ごとの自給率ベクトルとして扱う。
$$a_g = 1-\frac{D_g}{X_g + D_g - E_g} \tag{3.1}$$
$D_g$ は輸入、$X_g$ は域内生産、$E_g$ は輸出である。対象はエネルギー、食料、水、鉱物、工業製品、設備更新、情報、医療、人材、技術、知識である。これに外部供給停止後の生存期間を加える。

許容する外部流れはシナリオごとに指定する。太陽光、大気、降水、周辺環境への放熱は全シナリオで許容する。情報の流入と移民は S1 以降では許容しない。したがって本稿の「完全外部停止」も熱力学的には開放系である。

## 3.4 持続可能性の定義

期間 $H$ の持続可能性とは、$0\le t\le H$ でサービス水準 $s(t)\ge s_{\min}$ が保たれることをいう。長期定常とは、備蓄を取り崩さずに $H\to\infty$ で成立することをいう。備蓄による有限期間の自律性は長期定常を含意しない。

## 3.5 技術水準の定量化

技術水準は、パラメータベクトル $T$(自動化率、循環率、発電方式など)と、本プロジェクトの主張水準 Level 0–6 で表す(`docs/technology_readiness.md`)。これは既存のTRLとは別の管理分類である。

## 3.6 生活水準の定量化

生活水準 $q$ は、日本2014年の一人当たり最終消費ベクトルに対する一律の倍率とする。適正な生活に必要なエネルギーは現在より大幅に少ないとの推計があり[L057]、$q<1$ を直ちに貧困とみなすことはできない。一方、一律の縮小は医療と奢侈品を同率で減らすため、厚生の指標としては粗い。

# 第4章 文明の物理的制約

## 4.1 エネルギー保存則

年平均の発電端電力 $G$ は、送電損失率 $\ell$ のもとで全需要を賄わねばならない。
$$(1-\ell)\,G \ \ge\ \sum_s e_s x_s + e_h qP + e_v P_v + e_a L_a + \epsilon_R R \tag{4.1}$$
右辺は順に産業、家計、植物工場、自動化設備、低品位資源回収である。エネルギー量の充足は瞬間的な供給能力を保証しないため、最大需要に対する条件を別に課す(第6章)。

燃料需要は電化係数 $\varphi$(燃料1 GJの代替に要する電力)で電力に換算する。$\varphi$ はヒートポンプでは1未満、合成燃料では1を超える。熱と電力は等価でないため、この換算は温度水準を失う近似である。

## 4.2 物質収支

代表物質について、使用中ストック $U$、備蓄 $S$、散逸 $W$ の3つの貯留を考える。寿命 $\tau$ の製品から毎年 $o=U/\tau$ が廃棄され、割合 $\rho$ が回収される。
$$\begin{aligned}
U(t+1)&=U(t)-o(t)+m(t)\\
S(t+1)&=S(t)+\rho\,o(t)+g(t)-m(t)\\
W(t+1)&=W(t)+(1-\rho)\,o(t)
\end{aligned}\tag{4.2}$$
$m$ は投入、$g$ は採取または外部流入である。3式を加えると $U+S+W$ の増分は $g$ のみとなり、質量が保存する。回収物は必ず $S$ を経由するため、回収と投入が二重に計上されない。

$U$ を一定に保つ場合 $m=o$ なので、$g=0$ なら備蓄は毎年 $(1-\rho)m$ ずつ減る。よって枯渇年数は
$$T=\frac{S_0}{(1-\rho)\,m} \tag{4.3}$$
である。$\rho<1$ なら $T$ は必ず有限であり、循環率の改善は寿命を延ばすが定常性を与えない。長期定常の条件は $g\ge(1-\rho)m$ である。

![図3 物質循環の3貯留モデル](figures/fig03_material_cycle.svg)

*図3 物質循環の3貯留モデル*

![図4 備蓄枯渇までの年数](figures/fig10_recycling_lifetime.svg)

*図4 備蓄枯渇までの年数*

## 4.3 熱力学的制約

散逸した元素は、地殻の普通の岩石から回収し直すことが原理的には可能である(Level 4)。元素 $i$ の地殻濃度を $c_i$[L081]†、回収率を $\eta_R$ とすると、同じ岩石から全元素を同時に回収できるので、必要岩石量は和ではなく最大値で決まる。
$$R=\max_i \frac{(1-\rho_i)\,m_i}{c_i\,\eta_R} \tag{4.4}$$
銅の濃度は約28 ppmと低いため、基準パラメータでは銅が律速し、一人当たり年286 tの岩石処理を要する。循環率90%なら57 tに減る。前者は、金属を実際に散逸させる文明が普通岩に頼ることの非現実性を示す数字と読むべきである。

消費したエネルギーは最終的にほぼすべて熱になる。一辺 $L=\sqrt A$ の領域上の混合層を箱とみなすと、昇温 $\Delta T$ のもとで放射と水平移流が運び去る熱は
$$Q_{\max}(A)=\Delta T\left(\lambda_r A+\rho_a c_p H u\sqrt A\right) \tag{4.5}$$
となる。第2項は風が抜ける断面積 $HL$ に比例する。面積当たりの許容排熱は規模が大きいほど $A^{-1/2}$ で低下し、放射だけの極限 $\lambda_r\Delta T$ に近づく。大きな文明ほど排熱に関して不利になる。関東地方の面積で $\Delta T=1$ K とすると約19 W/m²、総量618 GWである。比較として、人為起源排熱の現状は西欧平均で0.68 W/m²、米国本土で0.39 W/m²とされる[L053]。式(4.5)は海風、鉛直混合の日変化、蒸発を省いた桁の見積りである。移流された熱は域外の環境へ移るだけで消えない。惑星全体ではエネルギー消費の指数成長自体が居住性の制約となる[L075]。

![図5 許容排熱密度と面積](figures/fig20_heat.svg)

*図5 許容排熱密度と面積*

## 4.4 情報処理の物理的制約

論理的に不可逆な操作には1ビット当たり $k_BT\ln2$ 程度の発熱が伴う[L052]。300 Kで約$2.9\times10^{-21}$ Jである。1 GWを使っても理論上は毎秒約$3.5\times10^{29}$ビットの消去が可能であり、現在の計算機はこの限界から桁違いに遠い。したがって計算能力の現実的制約は物理限界でなく、計算機の製造・更新能力にある。

## 4.5 空間的制約

農地は食料、都市、発電と競合する。人工光栽培は農地を電力に置き換える。供給熱量 $f$ に対し、光合成有効放射から可食部への変換効率を $\eta_p$、LED効率を $\eta_L$、空調倍率を $h$ とすると
$$e_v=\frac{f\,h}{\eta_p\,\eta_L} \tag{4.6}$$
である。基準値では一人当たり7.3 kWとなり、日本の2009年の全電力消費(一人当たり約0.8 kW)のおよそ9倍に当たる。10段栽培で年700 t/haを超える小麦収量の可能性が報告されているが、エネルギー費用の低減が課題とされる[L056]。

## 4.6 時間的制約

設備の年間除却率 $\delta$ のもとで更新を止めると、設備は $(1-\delta)^t$ で減る。WIODの日本の投資額と資本ストックの比から $\delta=0.073$ と概算され、更新停止後10年で半減する。技術文明の時間的な余裕は、知識の喪失より先に設備の劣化によって限られる可能性がある。

# 第5章 文明の産業構造

## 5.1 必要産業の分類

WIODの56部門を21部門に集約した。鉱業、石油精製、電気・ガスは金額ではなく物理量で扱うため、産業部門から分離した。貿易可能な8部門(農林水産、食品、軽工業、化学・医薬、窯業土石、金属、電子・光学、機械・輸送機)には最小規模を課し、その他は域内供給とする。

## 5.2 生産ネットワーク

部門 $j$ が産出1単位当たり部門 $i$ から投入する額を $a_{ij}$ とする。輸入品も含む投入係数を用いる。閉鎖系では輸入投入も域内で作る必要があるためである。これは輸入品が国内と同じ技術で作られるとみなす国内技術仮定(domestic technology assumption)であり、原油のように国内に対応する産業がない品目には適用できない。

![図6 日本の産業間依存ネットワーク](figures/fig05_industry_network.svg)

*図6 日本の産業間依存ネットワーク*

係数が一定の閾値以上の投入を不可欠とみなすと、連鎖停止の結果は閾値 $\tau$ に強く依存する。$\tau=0.01$ では48部門が一つの強連結成分をなし、ほぼどの部門の停止も全体に及ぶ。$\tau=0.05$ では最大の影響を与えるのは鉱業と石油精製で、産出の52%が失われる(EXP-008)。強連結成分の大きさは操業能力の指標として不十分である。$\tau=0.03$ では、10%の部門を無作為に止めると強連結成分は元の68%の大きさを保つのに、操業できる産出は6%しか残らない。

![図7 部門停止と輸入停止の影響](figures/fig15_cascade.svg)

*図7 部門停止と輸入停止の影響*

## 5.3 再帰的依存関係

工作機械は工作機械で作られる。この再帰は、投資を最終需要でなく内生的な投入とみなすことで表せる。資本係数を $k_j$、除却率を $\delta$、投資財の部門構成を $b$ とすると、定常状態の拡大投入係数は
$$\tilde A=A+b\,(\delta k)^{\top} \tag{5.1}$$
となる。すべての設備を更新しながら正の消費を生み出せる必要十分条件は $\rho(\tilde A)<1$ である(ホーキンス・サイモン条件[L010]†の拡張)。日本の係数では $\rho(A)=0.50$ に対し $\rho(\tilde A)=0.59$ であり、集約した価値額の意味では再生産可能である。ただし21部門への集約は、特定の露光装置や軸受が国内に存在しないという事実を隠す。この条件は必要条件の一部とみなすべきである。

## 5.4 最小生産規模

最小規模の直接の統計はない。そこで、国内供給率が70%以上である国のうち当該部門の産出が最小の国を探し、その産出額 $M_s$ を「概ね自給している国が現に存在する規模」とした(表5.1)。

| 部門 | 規模 $M_s$ | 基準となった国 |
|---|---:|---|
| 農林水産 | 1.0 | CYP |
| 食品 | 6.4 | HRV |
| 軽工業 | 81.0 | IDN |
| 化学・医薬 | 174.4 | BRA |
| 窯業土石 | 2.3 | GRC |
| 金属 | 69.7 | AUS |
| 電子・光学 | 39.8 | RUS |
| 機械・輸送機 | 229.0 | BRA |

: 表5.1 観測された最小複合体規模(国内供給率70%以上、WIOD 2014年、単位は十億ドル/年)

この指標には逆向きの偏りがある。残る3割の輸入に高度な品目が集中していれば真の最小規模を過小に、各国が最小化を目指していない分だけ過大に評価する。電子・光学機器の基準国がロシアになることは、供給率の高さが能力の高さを意味しないことの例でもある。閾値を80%に上げると電子・光学機器を満たす国がなくなる(最大はロシアの75%)。このため $M_s$ に倍率 $\kappa\in[0.1,3]$ を掛け、主要な不確実性として扱う。

## 5.5 設備の再生産可能性

設備の更新には資材と労働と母機の三つが要る。本稿は前二者を量的に扱い、母機の同一性(どの装置がどの装置を作るか)は後続研究020に委ねる。

# 第6章 統合数理モデル

## 6.1 状態変数

変数の一覧、単位、時間分解能、取得方法は `docs/variables.md` に示す。静的モデルの主要変数は、人口 $P$、部門産出 $x_s$、設備能力 $\bar x_s$、輸入 $D_s$、輸出 $E_s$、国内生産の有無 $z_s\in\{0,1\}$、露地と植物工場で養う人口 $P_f,P_v$、電源別電力 $G_{pv},G_f$、核融合炉数 $n_f\in\mathbb Z_{\ge0}$、面積 $A$、岩石処理量 $R$、総投資 $I$、自動化された労働 $L_a$ である。

## 6.2 目的関数

$$\min\ (P,\ A,\ G,\ D) \tag{6.1}$$
4目的を重み付き和にはまとめない。各目的の単独最小化、辞書式最小化、$\varepsilon$制約法[L047]†でパレート最適解を調べる。

## 6.3 制約条件

**財の収支。** 産出は中間投入、消費、設備更新、輸出を賄う。
$$x + D - E \ \ge\ A x + q\,c\,P + b\,I \tag{6.2}$$

**能力と最小規模。** 余裕率 $r$ を確保し、国内生産する部門は最小規模以上の能力を持つ。
$$(1+r)\,x_s\le \bar x_s,\qquad \kappa M_s z_s\le \bar x_s \le \Omega z_s \tag{6.3}$$

**労働。** 労働の割合 $\sigma$ は稼働率によらず設備能力に比例し、残りは産出に比例すると仮定する。
$$\sum_s l_s\!\left[(1-\sigma)x_s+\sigma\tfrac{\bar x_s}{1+r}\right]-L_a+L_E+L_R\ \le\ \lambda P \tag{6.4}$$
$$L_a=\alpha\sum_s w_s l_s\!\left[(1-\sigma)x_s+\sigma\tfrac{\bar x_s}{1+r}\right] \tag{6.5}$$
$w_s$ は自動化可能な割合、$\alpha$ はそのうち実際に代替された割合である。代替した労働1 FTE当たり電力と設備を必要とし、それらは式(4.1)と(6.7)に加わる。自動化は無償ではない。

**知識。** 研究開発部門の能力は最小要員を満たす。
$$l_{RND}\,\bar x_{RND}\ge N_K \tag{6.6}$$

**投資。** 余裕分を含む全設備の除却を補填する。$k_s$ は実績の資本産出比なので平時の遊休をすでに含み、$r$ はそれに上乗せする余裕である。
$$I=\delta\sum_s k_s\bar x_s+\sum_{j\in\text{エネルギー等}}\frac{\text{設備費}_j}{\text{寿命}_j} \tag{6.7}$$

**核融合。** 年間発電量と、1基が停止しても最大需要を満たす条件を別々に課す。$u$ は1基の正味出力、$z_f$ は採用の有無である。
$$G_f\le u\,\mathrm{CF}\,n_f,\qquad (n_f-z_f)\,u\ \ge\ \pi\,G_f \tag{6.8}$$

**土地・水・熱。**
$$(1-\nu)A\ \ge\ a_fP_f+a_vP_v+a_uP+\sum_s a_s\bar x_s+a_{pv}G_{pv}+a_n n_f+a_RR \tag{6.9}$$
$$\theta\,\omega\,A\ \ge\ w_a a_f P_f+w_u(1-r_w)P \tag{6.10}$$
$$G_f/\eta_f+\dot q_m P\ \le\ Q_{\max}(A) \tag{6.11}$$
$\nu$ は自然環境の留保割合、$\omega$ は流出高、$\theta$ は取水可能割合である。太陽光は元来その場で熱になる日射を利用するため、第一近似で(6.11)に含めない。$Q_{\max}$ は凹関数なので(6.11)の実行可能集合は凸であり、弦による折れ線で安全側に近似する(誤差1.5%以内をテストで確認)。

**物質。** 各元素の散逸分を輸入または岩石処理で補う(式(4.4)を線形不等式で表したもの)。
$$g_i^{imp}+c_i\eta_R R\ \ge\ (1-\rho_i)\,m_i \tag{6.12}$$

**外部依存。** 貿易財の輸入割合に上限 $\bar d$ を課し、輸入額は輸出額以下とする。

## 6.4 動的モデル

静的モデルは定常状態だけを扱う。過渡は、1歳階級のコーホート人口、設備 $K$、物質(式4.2)を結合した年次モデルで調べる。
$$K(t+1)=(1-\delta)K(t)+\vartheta(t)\,u(t)\,I^{*}(t) \tag{6.13}$$
$I^*$ は目標設備への不足分、$\vartheta$ は物質の充足率、$u$ は労働の充足率である。サービス水準は $s(t)=\min(u, K/K^*)$ とする。

## 6.5 多目的最適化

整数変数は国内生産の選択と炉数だけであり、HiGHS[L048]で相対ギャップ$10^{-4}$まで解く。モンテカルロ計算では整数条件を緩和し、その誤差は最大0.08%であった(EXP-009)。

## 6.6 モデルの数学的性質

**命題1(規模不変性)。** $M_s=0$、$N_K=0$ とし、整数条件を外すと、(6.2)–(6.12)のある実行可能解に対し、その $t$ 倍($0<t\le1$)も実行可能である。よって $\inf P=0$ である。

*証明。* (6.11)以外の制約は全変数について1次同次であり、$t$ 倍で保たれる。(6.11)は $Q_{\max}$ が凹で $Q_{\max}(0)=0$ なので $Q_{\max}(tA)\ge tQ_{\max}(A)$ となり保たれる。□

したがって最小人口が正となるのは、最小規模、固定的な知識要員、整数性がある場合に限る。最小人口の数値は、これらの不可分性をどう測るかに直接支配される。

**命題2(臨界生活水準)。** 生活水準 $q$ を一人当たりで支えるのに要する労働の下限を $n(q)$ とする($M_s=N_K=0$ としたときの値)。$n(q)>\lambda$ ならば、人口をいくら増やしても実行不可能である。

*証明。* 最小規模と固定要員は制約を加えるだけで必要労働を減らさない。よって任意の $P$ で必要労働は $n(q)P$ 以上であり、$n(q)P>\lambda P$ は(6.4)に反する。□

$n(q^*)=\lambda$ となる $q^*$ を臨界生活水準と呼ぶ。($n(q)$ は面積を自由とし、排熱制約が効かない電源構成で評価する。)

**命題3(臨界点での挙動)。** 単純化した場合($r=0$、遊休設備の投資を無視)、必要労働は
$$W(P)=n(q)P+\sigma\sum_s l_s\max(0,\ \kappa M_s-\xi_s(q)P) \tag{6.14}$$
となる。$\xi_s$ は一人当たり所要産出である。$n(q)\le\lambda$ なら $P\ge\max_s \kappa M_s/\xi_s$ で余剰項が消え、必ず実行可能となる。よって $q\uparrow q^*$ のとき最小人口は無限大に発散せず、有限値にとどまったまま、$q>q^*$ で解が突然消滅する。

この性質は図15の数値解と整合する。縮小に伴う非線形性は、滑らかな悪化ではなく成立と不成立の間の不連続として現れる。

# 第7章 データと研究方法

## 7.1 使用データ

主データは WIOD 2016年版の国別産業連関表と社会経済勘定[D001; L011]、2013年版の環境勘定(2009年、日本の部門別エネルギー使用)[D004]、世界銀行の世界開発指標[D010]である。いずれもCC BY 4.0で、取得日時とSHA-256を `data/metadata/` に記録した。e-Stat、USGS、FAOSTAT等は今回取得していない。

## 7.2 データ前処理

元データは変更せず、2014年の43か国表を抽出した。日本の表は行方向の収支誤差が$10^{-3}$百万ドル未満である。台湾は世界銀行の人口統計にないため、人口を用いる比較から除いた。日本表で産出が0の部門(法務・会計など)は隣接部門に含まれているとみなし、集約時に統合した。

## 7.3 パラメータ推定

全72パラメータを根拠により A(処理済み実データから算出)、B(文献・公的資料)、C(本研究の仮定)、D(導出)に区分した。内訳はA 2、B 8、C 59、D 3である。**大半は仮定(C)であり、Bの多くも検索結果の抜粋で確認した段階で原文は未確認である。** 探索範囲は統計的な信頼区間ではない。

エネルギー原単位は2009年のエネルギー使用量を2014年の産出額で割ったもので、年次、価格、為替の不整合を含む。

## 7.4 シミュレーション手法

表7.1の10実験を実施した。乱数シード、設定とデータのハッシュ、環境は `results/EXP-xxx/run.json` に記録される。

| 実験 | 内容 | データ区分 |
|---|---|---|
| EXP-001 | 日本の産業連関分析 | 実測 |
| EXP-002 | 国際比較と最小規模の指標 | 実測 |
| EXP-003 | シナリオ S0–S8 | 実測係数+仮定 |
| EXP-004 | パレートフロント | 実測係数+仮定 |
| EXP-005 | 一因子掃引、関東の面積での成立領域 | 実測係数+仮定 |
| EXP-006 | モンテカルロ(各1500標本) | 実測係数+仮定 |
| EXP-007 | 長期動態 | 計算例 |
| EXP-008 | 連鎖停止 | 実測係数+仮定の閾値 |
| EXP-009 | 検証 | 解析 |
| EXP-010 | Sobol' 感度分析 | 実測係数+仮定 |

: 表7.1 実験一覧

## 7.5 検証方法

合成経済での解析解との一致、財・エネルギー・質量の収支の独立な再計算、非負性、能力制約、実行不可能性の検出、単調性、再現性、数値回帰を自動テストで確認した。これらは実装の正しさ(verification)の確認である。現実の再現(validation)は、閉鎖系の高度技術文明の観測例がないため直接には行えない。

## 7.6 不確実性評価

入力の不確実性はラテン超方格標本(EXP-006)とSobol'指数[L064]†(EXP-010)で伝播させる。最小人口は実行不可能な標本では定義されないため、Sobol'指数は有界量 $P_{ref}/(P_{ref}+P_{\min})$($P_{ref}=1000$万人、実行不可能なら0)について計算した。モデル構造の誤差(集約、線形性、定常性)はこの方法では評価されない。

# 第8章 現代文明の基準モデル

## 8.1 日本経済の産業構造

2014年の日本の産出は8.67兆ドル、就業者は61.2百万人である。輸入を国内技術で代替し輸出をなくした場合の必要就業者は62.7百万人と計算され、実績とほぼ同じである。貿易がおおむね均衡していれば、輸入に体化された労働と輸出に体化された労働が相殺するためであり、「自給しても労働は余り増えない」という一般的結論ではない。この計算は、存在しない資源を国内技術で生産できると仮定し、また必要な産業が規模の不利なく揃うとみなしている。

## 8.2 資源依存

鉱業品(原油、ガス、石炭、鉱石を含む)の輸入比率は87%である。

## 8.3 エネルギー依存

世界銀行の統計では、日本のエネルギー純輸入比率は2014年に95.6%、2024年に87.3%である。2009年の最終的な電力消費は年平均106 GW、燃料は350 GW、化学原料用ナフサは45 GWであった。脱燃料化の量的な中心は、現在の電力の置換ではなく燃料の置換にある。

## 8.4 人口と労働

就業者は人口の48.1%である。設備更新を含めて一人当たり消費を支えるのに要する労働は、エネルギー部門を除き人口の45.5%であり、供給との差は小さい。後述の通り、この僅差が結果の感度を高めている。

## 8.5 土地利用

耕地は402万ha(2024年)、森林は国土の68%である。基準の食事構成での一人当たり農地は1,015 m²と見積もった。現在の耕地は一人当たり約324 m²であり、差は輸入食料・飼料が担う。

## 8.6 外部供給停止時の影響

備蓄と代替を無視し、投入係数が2%以上の投入を不可欠とみなすと、輸入停止により操業可能な産出は13%まで低下する(図7右)。鉱業品の国内供給率がそのまま全体を縛るためである。閾値を10%とすると76%が残る。現実は備蓄、代替、優先配分により両者の間を時間的に推移すると考えられるが、本稿ではその経路を推定していない。

# 第9章 数値実験

## 9.1 実験条件

シナリオを表9.1に示す。S1–S7は工業製品、食料、燃料の輸入を認めず、一次金属等の原料輸入だけを認める。S8はそれも止める。S0では日本2014年の貿易財の輸入割合(20%)を上限とし、どの産業を国内に持つかを最適化する。各解は、人口、面積、電力の順の辞書式最小解である。

| | シナリオ | $q^*$ | $P$ (q=1) [百万人] | $A$ [千km²] | $G$ [GW] | $P$ (q=0.7) [百万人] | $A$ [千km²] | $G$ [GW] |
|--|------|--:|--:|--:|--:|--:|--:|--:|
| S0 | 現代技術・国際分業 | ― | 14.6 | 55.5 | 35 | 2.4 | 9.2 | 10 |
| S1 | 現代技術・外部供給制限 | 0.93 | ― | ― | ― | 8.6 | 32.8 | 24 |
| S2 | 高度自動化 | 1.34 | 5.1 | 19.5 | 29 | 3.1 | 11.7 | 16 |
| S3 | 大規模核融合 | 0.99 | ― | ― | ― | 7.5 | 28.5 | 20 |
| S4 | 高度資源循環 | 0.93 | ― | ― | ― | 8.6 | 28.6 | 24 |
| S5 | 人工環境・立体農業 | 0.93 | ― | ― | ― | 8.6 | 32.8 | 24 |
| S6 | 次世代巨大建築 | 0.91 | ― | ― | ― | 9.1 | 34.6 | 26 |
| S7 | 統合(シナガワレイル) | 1.41 | 4.5 | 15.0 | 25 | 2.9 | 9.5 | 15 |
| S8a | 完全外部停止・現代技術 | 0.84 | ― | ― | ― | 11.3 | 42.8 | 55 |
| S8b | 完全外部停止・統合技術 | 1.39 | 4.6 | 15.4 | 28 | 2.9 | 9.6 | 16 |

: 表9.1 シナリオ別の最小解(中央値パラメータ)。「―」は実行不可能

## 9.2 最小人口

$q=1$ では、技術を一つだけ変えたシナリオのうち実行可能なのは自動化(S2)だけであった。核融合単独(S3)の臨界生活水準は0.99で、わずかに1に届かない。中央値パラメータの S1 では $q^*=0.93$ であり、1割に満たない不足が成否を分けている。**「現代技術では日本の生活水準を閉鎖系で維持できない」という判定は、この僅差に依存する。** 実際、本稿の作成中に余裕設備の投資費用の計上漏れを修正したところ、S3の判定は成立から不成立へ変わった。他の値を固定したまま就業率を0.48から0.517へ上げるだけで実行可能になる。

モンテカルロ計算(表9.2)では、S1の$q=1$で実行可能な標本は1%にとどまる。消費を70%に下げると88%が実行可能になる。

| シナリオ | $q$ | 実行可能な標本 | 5% | 50% | 95% |
|---|---:|---:|---:|---:|---:|
| S1 | 1.0 | 1% | ∞(実行不可能) | ∞(実行不可能) | ∞(実行不可能) |
| S1 | 0.7 | 88% | 1.9 | 9.4 | ∞(実行不可能) |
| S7 | 1.0 | 90% | 0.7 | 4.9 | ∞(実行不可能) |
| S8b | 1.0 | 83% | 0.8 | 5.8 | ∞(実行不可能) |

: 表9.2 最小人口の不確実性(百万人)。分位点は実行不可能な標本を無限大とみなして計算した

![図8 最小人口の累積分布](figures/fig17_uncertainty.svg)

*図8 最小人口の累積分布*

## 9.3 最小面積

人口最小解の所要面積は一人当たり約3,792 m²で、農地だけでなく水に支配される。農地の取水を年0.9 mと仮定したためであり、0.4 m以下なら制約は土地に移り、S1では約2,222 m²となる(図9)。天水畑の割合という、文明論からは些末に見える変数が面積の推定を4割以上動かす。

![図9 一人当たり面積を決める制約の切替わり](figures/fig07_area_constraint.svg)

*図9 一人当たり面積を決める制約の切替わり*

![図10 土地利用の内訳](figures/fig06_land_use.svg)

*図10 土地利用の内訳*

## 9.4 必要エネルギー

人口最小解の電力需要は一人当たり2.8–6.0 kWである(図11)。S7で面積を最小化すると食料の84%が植物工場に移り、12.1 kWへ増える。

![図11 電力需要の内訳](figures/fig02_energy.svg)

*図11 電力需要の内訳*

## 9.5 必要資源

外部停止(S8)では散逸した銅の補填が岩石処理量を決める。S8aの$q=0.7$では一人当たり年200 tを処理し、そのために電力需要の約4割を費やす。S8bでは循環率90%により57 tに減る。このシナリオの最小人口全体では年約2.7億tの岩石に相当する。計算上は可能でも、尾鉱の環境影響は評価していない。

## 9.6 必要産業

S0で輸入上限を20%とすると、$q=1$では農業と化学を外部に委ねる解が選ばれた。依存率を許すほど最小人口は下がり、最後に残る自給分ほど高くつく(図12)。計算した上限の格子では、$q=1$は依存率10%の許容で初めて実行可能になり、最小人口は35.8百万人、30%で10.9百万人となる。輸入品の構成は価格1の下での最適化の結果であり、産業政策上の推奨ではない。

![図12 外部依存率と最小人口](figures/fig13_dependence.svg)

*図12 外部依存率と最小人口*

## 9.7 パレート最適解

S7では、面積を15.0千km²から4.9千km²へ減らすと、最小人口は4.5百万人から6.9百万人へ、電力は25 GWから83 GWへ増える(図13)。農地を電力と設備に置き換えるほど、それを支える労働者が要る。

![図13 面積・人口・電力のパレートフロント](figures/fig12_pareto.svg)

*図13 面積・人口・電力のパレートフロント*

## 9.8 感度分析

S1では生活水準が支配的で(総合指数0.86)、S7では生活水準(0.38)、最小規模倍率 $\kappa$(0.34)、自動化率(0.28)が大きい(図14)。S7の三者の差は推定誤差と同程度で、順位は確定できない。生活水準は規範的に選ぶ量なので、知識の不足としての不確実性は $\kappa$ が最大である。$\kappa$ を約0.1から3まで動かすとS7の最小人口は約0.7から14百万人へ、ほぼ比例して動く。最小規模の基準とする国内供給率を70%から50%に緩めるだけでも1.2百万人に下がる。

![図14 Sobol' 感度指数](figures/fig14_sensitivity.svg)

*図14 Sobol' 感度指数*

## 9.9 臨界条件

最小人口は $q$ とともに増え、臨界値で突然解がなくなる(図15)。命題3の通り発散ではなく消滅である。臨界生活水準は自動化率0で0.93、0.6で1.34である。

![図15 生活水準と最小人口](figures/fig19_critical_living.svg)

*図15 生活水準と最小人口*

外部停止後の長期動態の計算例(初期人口2000万人、$q=0.7$)を図16に示す。循環率0.9、備蓄10年分では、人口が一定でもサービス水準は132年で80%を割る。合計特殊出生率が1.42のまま推移すると、物質がいかに豊富でも約203年、1.15では約134年で最小規模を維持する労働が不足する。人口の再生産は物質循環と同格の制約である。

![図16 外部供給停止後の長期動態](figures/fig18_longrun.svg)

*図16 外部供給停止後の長期動態*

# 第10章 技術進歩による制約の緩和

## 10.1 核融合発電

S3は、S1に比べ臨界生活水準を0.93から0.99へ引き上げる。効いているのは燃料の豊富さではなく、太陽光と蓄電の更新投資が減ることである。この優位は仮定した設備費(4–15千ドル/kW)に依存する。核融合炉は未実証(Level 4)であり、現在の物理・技術水準ではトリチウム自給の要件を満たせないとの評価がある[L060]。本稿は自給の成立を仮定している。同等の費用と利用率を持つ他の電源でも同じ計算結果になり、核融合固有の利点を示したものではない。

## 10.2 人工知能

知識労働の自動化可能割合は0.3–0.6と仮定した。根拠は弱い。人工知能の計算機は電力よりも半導体の更新を通じて文明を縛るが、集約モデルではその区別ができない。

## 10.3 ロボティクス

自動化は、今回調べた単独の技術のうち最小人口を最も下げた。S1の$q=1$では $\alpha\ge0.15$ で実行可能になり(格子間隔0.05)、$\alpha=0.6$ で5.1百万人となる(図17)。ただし固定要員、非自動化労働、ロボットの更新が残るため、$\alpha=0.9$ でもゼロにはならない。

![図17 自動化率と最小人口](figures/fig08_automation.svg)

*図17 自動化率と最小人口*

## 10.4 資源循環

原料輸入が可能なS4では、循環は最小人口を変えず、水の再利用により面積だけを減らす。循環の価値は外部停止下で現れる。S8の臨界生活水準は、循環率5割の現代技術で0.84まで下がる。

## 10.5 立体型都市

農地と水が面積を支配する条件では、都市の立体化は所要面積をほとんど減らさず、資本費の分だけ最小人口を増やした(S6)。立体化が意味を持つのは、食料生産を農地から切り離した後である。

## 10.6 次世代建築技術

電磁力を利用した構造は、性能、停電時の安全性、エネルギー収支の根拠がなく、モデルに含めていない(Level 5)。

## 10.7 技術間の相互作用

$q=0.7$での最小人口の低下は、自動化単独で64%、核融合単独で13%、統合(S7)で67%である。統合の効果は個別の低下率を独立に掛け合わせた値とほぼ同じか小さく、大きな相乗効果は見られない。面積については異なる。植物工場は大電力と結びついて初めて面積を減らすが、増えた排熱が新たな下限を作る(図18)。許容昇温0.3 Kでは、電力を増やしても一人当たり面積は約1,428 m²で下げ止まる。1 Kでは約764 m²である。**エネルギーが豊富でも面積制約はなくならず、土地から排熱へと置き換わる。**

![図18 電力供給と必要面積](figures/fig09_energy_area.svg)

*図18 電力供給と必要面積*

# 第11章 シナガワレイルへの適用

本章の数値は中央値パラメータによる条件付きの計算であり、設計値ではない。

## 11.1 設計要求

関東地方1都6県と同程度の面積(32,424 km²)で、外部の工業製品、食料、燃料に依存せず、$q\approx1$ を維持することを要求とする。

## 11.2 成立条件

図19に成立領域を示す。$q=1$を満たすのに必要な自動化率は、現代技術(S1)で0.450以上、核融合(S3)で0.375以上、統合技術(S7)で0.375以上である(格子間隔0.075)。現代技術のS1は、$q=0.7$まで下げても最小人口の所要面積が32.8千km²となり、関東の32.4千km²をわずかに超える。灌漑強度を0.3 m/年とすればこの超過は解消する。関東の面積を課さない場合よりも条件が厳しいのは、水と土地が人口の上限を与え、規模の利益を得る前に頭打ちになるためである。

![図19 関東地方の面積での成立領域](figures/fig11_feasible_region.svg)

*図19 関東地方の面積での成立領域*

## 11.3 産業構成

自律を求める限り8つの貿易財部門すべてが必要で、人口が数百万人の規模では、軽工業、化学、金属、電子、機械、研究開発の設備が最小規模に縛られて遊休する。小さな文明の弱点は資源よりも、稼働率の低い産業を抱える労働負担である。

## 11.4 都市規模

統合技術で面積を関東に固定したときの人口は、下限4.5百万人、上限31.7百万人となった。上限では食料をすべて人工光で作り、電力は年平均417 GW(日本の2009年の電力消費の約4倍)に達し、土地と排熱が同時に限界となる。露地農業に頼る S2 では上限は8.6百万人である。

すなわち、この上限を超える人口を抱えたまま自律する関東規模の文明は、統合技術を仮定しても本モデルでは支持されない。

## 11.5 インフラ構成

形状については次の定性的な示唆だけが得られる。(i) 農地を残すなら都市の高層化は面積をほとんど節約しない。(ii) 高密度化を進めると排熱が限界になるため、風の抜ける細長い形や水辺との接触が有利になりうる。(ii)は式(4.5)の断面積の項からの推論で、形状の計算はしていない。

## 11.6 未解決の技術的課題

トリチウム自給、半導体製造装置の小規模内製、主食の人工光栽培の実証値、AIによる専門労働の代替限界、散逸金属の回収が挙げられる。電磁力建築と巨大建築の寸法は本稿から導けない。

# 第12章 考察

## 12.1 支配的制約

中央値の周辺では、人口を決めるのは労働であり、その内訳は最小産業規模と生活水準である。面積を決めるのは水または農地、エネルギーが豊富な場合は排熱である。長期には物質の散逸と人口の再生産が加わる。エネルギーの総量は、単独では最小人口の支配的な制約ではなかった。

## 12.2 文明の最小規模

最小人口について本稿が言えるのは次の範囲である。経験的指標 $M_s$ を真の最小規模とみなすなら数百万人、$\kappa$ の範囲を認めるなら百万人未満から数千万人であり、標本の一部では成立しない。データは範囲を狭めない。むしろ、43か国のどれも電子部門を8割自給できていない事実は、真の最小規模が観測された国々の規模を超える可能性を残す。

## 12.3 モデルの妥当性

次の循環に注意が要る。最小規模を既存国の産出額で測れば、最小人口はその国々の人口と同程度の大きさになりやすい。本稿の人口推定は独立な予測ではなく、「現存する産業の規模を縮小できない場合に何が起きるか」の計算である。

日本の係数を使うことにも偏りがある。部門別の労働生産性は国により異なり、他国の係数を使えば必要労働は増減しうる。また、国内技術仮定は存在しない産業を平均的な生産性で立ち上げられるとみなす点で楽観的である。

## 12.4 研究の限界

主な限界を挙げる。(1) 21部門への集約が品目レベルの不可欠性を隠す。(2) 規模の経済を固定労働比率だけで表し、小規模化による技術選択の変化を扱わない。(3) 価格1での線形代替を仮定する。(4) 季節変動と季節間貯蔵を扱わず、太陽光中心のシナリオに楽観的である。(5) 水力、風力、地熱、核分裂を含めず、この点では悲観的である。(6) 労働時間を固定している。(7) 教育と技能の獲得期間を動学に含めていない。(8) 医療、行政、教育に最小規模を課していない。(9) 災害は余裕率でしか表していない。(10) 技術パラメータの大半は未検証の仮定である。詳しくは `logs/limitations.md` に示す。

## 12.5 宇宙文明への拡張可能性

地球外では大気、水、放熱の無償の供給がなくなり、式(6.9)–(6.11)が置き換わる。恒星間移動ではさらに質量当たりの制約が加わる。最小規模と知識継承の部分は原理的に共通である。ただし110人という入植者数の推定[L031]と本稿の値の隔たりは、生存と技術文明の再生産が別の問題であることを示している。超光速移動は既知の物理と重大な不整合があり(Level 6)、扱わない。

# 第13章 結論

最小成立文明の問いを統合モデルとして定式化し、縮約モデルで成立条件の構造を調べた。最小人口は不可分性によってのみ正の値をとり、生活水準には規模の拡大で超えられない上限がある。現代技術での自律は日本の2014年の生活水準に対してぎりぎり不足し、自動化がこの制約を最も強く緩める。豊富なエネルギーは土地制約を排熱制約に置き換える。数値としての最小人口は、成立する標本に限っても5–95%区間で37倍の幅を持ち、特定の値を主張できる段階にない。

| RQ | 本稿での到達点 | 確度 |
|---|---|---|
| 01 必要産業 | 8つの貿易財部門すべて。品目レベルは未解明 | 低 |
| 02 最小人口 | 条件付きで数百万人。範囲は百万人未満から数千万人、または不成立 | 低 |
| 03 最小面積 | 一人当たり約2,200–3,800 m²(露地農業)。水の仮定に依存 | 中〜低 |
| 04 必要エネルギー | 一人当たり電力 約3–6 kW、植物工場依存で約12 kW | 中〜低 |
| 05 資源循環 | $\rho<1$ なら備蓄は有限。定常には補填が必要 | 高(原理)/低(数値) |
| 06 自動化 | 単独技術で最大の効果。ゼロにはならない | 中 |
| 07 エネルギーと面積 | 排熱により下げ止まる | 中 |
| 08 支配的制約 | 労働(最小規模・生活水準)、次いで水・土地 | 中 |
| 09 停止の影響 | 鉱業・石油精製など上流。閾値に強く依存 | 低 |
| 10 再生産条件 | $\rho(\tilde A)<1$、人口置換、散逸補填。母機の閉包は未検証 | 中〜低 |
| 11 臨界現象 | 発散でなく不連続な消滅 | 高(モデル内) |
| 12 関東での技術水準 | 統合技術で自動化率 約0.375以上($q=1$) | 低 |

: 表13.1 研究課題への暫定的な回答

# 第14章 後続研究の体系

後続48研究の暫定案と依存関係を図20と `papers/index.md` に示す。確定した計画ではない。感度分析に基づけば、最優先は最小産業規模の同定(019)、次いで固定要員と自動化限界(039、036)、人口再生産(044)、流域水収支(032)である。核融合や巨大建築の詳細化は構想上は重要だが、本稿の範囲では最小人口の不確実性をほとんど減らさない。

![図20 後続研究の依存関係(暫定案)](figures/fig21_followups.svg)

*図20 後続研究の依存関係(暫定案)*

# 付録

## A 数式導出の補足

**式(5.1)の導出。** 定常状態では設備ストック $k_jx_j$ のうち毎年 $\delta k_jx_j$ を更新する。更新投資の部門構成を $b$($\sum_i b_i=1$)とすると、部門 $i$ への投資需要は $b_i\sum_j\delta k_jx_j$ である。財の収支 $x=Ax+b(\delta k)^\top x+y$ を整理して $(I-\tilde A)x=y$ を得る。非負行列 $\tilde A$ について $\rho(\tilde A)<1$ は $(I-\tilde A)^{-1}=\sum_n\tilde A^n\ge0$ と同値である。設備構成が部門によらず共通の $b$ であるという仮定は粗い。

**式(4.5)の導出。** 高さ $H$、幅 $L$ の断面を風速 $u$ の空気が通過し、出口で $\Delta T$ だけ昇温しているとすると、運び去る熱は $\rho_ac_p\,(HL)\,u\,\Delta T$ である。放射復元は面積に比例し $\lambda_rL^2\Delta T$ である。和をとり $L=\sqrt A$ とした。$\lambda_r$ の目安は黒体の $4\sigma T^3=5.4$ W/m²/K(288 K)で、温室効果により実効値は小さくなる。

**合成経済での解析解。** 投入と設備がなく、部門数 $N$、各部門の一人当たり消費 $c$、労働係数 $l$ が共通で、1部門だけに最小規模 $M$ がある場合、$\lambda P=lcNP+\sigma l(M-cP)$ より $P^*=\sigma lM/(\lambda-lcN+\sigma lc)$ となる。テストではこの値と数値解が相対誤差$10^{-5}$で一致する。

## B データ定義

`data/data_catalog.csv` と `docs/variables.md` を参照。

## C アルゴリズム

`algorithms/` に各手法の背景、計算量、適用条件、使用例を記した。

## D 主張から結果への追跡表

| 主張 | 式 | データ・設定 | 実装 | 実験 | 図表 |
|--------------|------|------------|--------------------------|----------|--------|
| 輸入依存率は人口とともに低下 | ― | D001, D010 | `experiments/run.py` exp002 | EXP-002 | 図1 |
| S1は$q=1$で実行不可能 | 6.2–6.12 | parameters, S1 | `optimization/mvc.py` | EXP-003, 006 | 表9.1, 9.2 |
| 臨界生活水準 | 命題2 | 同上 | exp003 `critical_q` | EXP-003, 005 | 図15 |
| 面積は水が支配 | 6.9, 6.10 | irrigation | `optimization/mvc.py` | EXP-005 | 図9 |
| 排熱が面積の下限を作る | 4.5, 6.11 | heat_* | `models/heat.py` | EXP-005 | 図18 |
| 備蓄は有限期間 | 4.3 | ― | `models/materials.py` | EXP-007 | 図4 |
| 銅が岩石量を律速 | 4.4 | L081, use_cu | `models/materials.py` | EXP-009 | 4.3節 |
| 連鎖停止は閾値に依存 | ― | D001, τ | `analysis/network.py` | EXP-008 | 図7 |
| 最小規模が最大の不確実性 | ― | 探索範囲 | `analysis/uncertainty.py` | EXP-010 | 図14 |

## E パラメータ一覧

| 記号名 | 基準値 | 範囲 | 単位 | 区分 | Level |
|:-------------|--:|:----|:-----|:-:|:-:|
| living\_standard | 1.0 | 0.5–1.2 | - | C | 1 |
| employment\_ratio | 0.481 | 0.42–0.52 | FTE/人 | A | 1 |
| scale\_multiplier | 1.0 | 0.1–3.0 | - | C | 5 |
| fixed\_share | 0.3 | 0.1–0.6 | - | C | 5 |
| knowledge\_staff | 0.15 | 0.03–0.6 | 百万FTE | C | 5 |
| reserve\_margin | 0.1 | 0.0–0.3 | - | C | 5 |
| energy\_intensity | 1.0 | 0.7–1.3 | - | C | 1 |
| electrification | 0.6 | 0.4–1.5 | GJe/GJfuel | C | 3 |
| feedstock\_elec | 2.0 | 1.5–3.0 | GJe/GJ | C | 3 |
| grid\_loss | 0.05 | 0.03–0.08 | - | C | 2 |
| peak\_factor | 1.4 | 1.2–1.7 | - | C | 1 |
| pv\_cf | 0.13 | 0.11–0.16 | - | C | 2 |
| pv\_land | 10.0 | 6.0–15.0 | m2/kWp | C | 2 |
| pv\_capex | 1.8 | 0.8–2.5 | k\$/kWp | C | 2 |
| pv\_life | 25 | 20–35 | 年 | C | 2 |
| storage\_hours | 18 | 10–72 | h | C | 3 |
| storage\_capex | 0.25 | 0.1–0.4 | k\$/kWh | C | 2 |
| storage\_life | 15 | 10–20 | 年 | C | 2 |
| storage\_loss | 0.1 | 0.05–0.2 | - | C | 2 |
| fusion\_unit | 0.5 | 0.3–1.0 | GWe(net)/基 | B | 4 |
| fusion\_cf | 0.7 | 0.4–0.85 | - | C | 5 |
| fusion\_capex | 8.0 | 4.0–15.0 | k\$/kWe | B | 5 |
| fusion\_life | 40 | 25–60 | 年 | C | 5 |
| fusion\_eff\_net | 0.3 | 0.2–0.4 | - | C | 4 |
| fusion\_staff | 0.001 | 0.0005–0.002 | 百万FTE/GWe | C | 5 |
| fusion\_land | 0.002 | 0.001–0.004 | 千km2/GWe | C | 5 |
| fuel\_eff | 0.45 | 0.4–0.55 | - | C | 2 |
| fuel\_price | 11.0 | 6.0–16.0 | \$/GJ | D | 1 |
| fuel\_capex | 1.0 | 0.7–1.5 | k\$/kWe | C | 2 |
| food\_supply | 2650 | 2200–2900 | kcal/人/日 | C | 1 |
| crop\_yield | 4.96 | 4.0–7.0 | kcal/m2/日 | B | 1 |
| livestock\_factor | 1.9 | 1.0–2.8 | - | C | 1 |
| vf\_photosynthesis | 0.035 | 0.02–0.06 | - | C | 3 |
| vf\_led | 0.65 | 0.5–0.8 | - | C | 2 |
| vf\_hvac | 1.3 | 1.15–1.6 | - | B | 2 |
| vf\_par | 167 | 100–300 | W/m2(日平均) | C | 3 |
| vf\_layers | 10 | 5–30 | 段 | B | 3 |
| vf\_capex | 1.5 | 0.7–3.0 | k\$/m2栽培面 | C | 5 |
| irrigation | 0.9 | 0.5–1.3 | m/年 | C | 1 |
| urban\_water | 205 | 120–260 | m3/人/年 | C | 1 |
| water\_reuse | 0.0 | 0.0–0.9 | - | C | 2 |
| runoff | 1.18 | 0.6–1.5 | m/年 | A | 1 |
| runoff\_use | 0.25 | 0.15–0.4 | - | C | 1 |
| land\_home | 95 | 60–130 | m2/人 | B | 1 |
| land\_public | 48 | 30–70 | m2/人 | B | 1 |
| land\_road | 113 | 50–130 | m2/人 | B | 1 |
| land\_industry | 0.63 | 0.4–1.2 | km2/十億\$ | D | 1 |
| nature\_share | 0.3 | 0.1–0.67 | - | C | 1 |
| stacking | 1.0 | 1.0–10.0 | - | C | 5 |
| stacking\_capex | 0.15 | 0.05–0.4 | - | C | 5 |
| automation | 0.0 | 0.0–0.9 | - | C | 5 |
| robot\_power | 3.0 | 1.0–10.0 | kW/代替FTE | C | 5 |
| robot\_capex | 100 | 30–300 | k\$/代替FTE | C | 5 |
| robot\_life | 8 | 5–12 | 年 | C | 5 |
| recycle\_fe | 0.5 | 0.3–0.95 | - | C | 2 |
| recycle\_cu | 0.5 | 0.3–0.95 | - | C | 2 |
| recycle\_al | 0.5 | 0.3–0.95 | - | C | 2 |
| recycle\_p | 0.2 | 0.1–0.9 | - | C | 3 |
| recycle\_ag | 0.5 | 0.2–0.95 | - | C | 2 |
| use\_fe | 211 | 150–250 | t/百万\$(金属部門) | D | 1 |
| use\_cu | 8.0 | 4–12 | kg/人/年 | C | 1 |
| use\_al | 30 | 15–40 | kg/人/年 | C | 1 |
| use\_p | 2.5 | 1.5–4.0 | kg/人/年 | C | 1 |
| use\_ag | 0.005 | 0.002–0.02 | kg/人/年 | C | 1 |
| rock\_recovery | 0.5 | 0.2–0.8 | - | C | 4 |
| rock\_energy | 0.3 | 0.1–1.0 | GJe/t岩石 | C | 4 |
| rock\_staff | 20 | 10–50 | FTE/Mt | C | 4 |
| rock\_capex | 20 | 10–50 | \$/(t/年) | C | 4 |
| heat\_dT | 1.0 | 0.5–3.0 | K | C | 1 |
| heat\_rad | 3.0 | 1.5–5.0 | W/m2/K | C | 1 |
| mix\_height | 800 | 300–1500 | m | C | 1 |
| wind\_speed | 3.0 | 1.5–5.0 | m/s | C | 1 |

: 表E.1 パラメータ。区分 A=実データから算出、B=文献・公的資料、C=仮定、D=導出

![図21 水循環の模式図](figures/fig04_water_cycle.svg)

*図21 水循環の模式図*

# 参考文献

- **[D001]** World Input-Output Database 2016 Release. DataverseNL. https://doi.org/10.34894/PJ2M1C
- **[D004]** World Input-Output Database 2013 Release (Environmental Accounts). DataverseNL. https://doi.org/10.34894/XDTAUZ
- **[D010]** World Bank, World Development Indicators. https://api.worldbank.org/v2/
- **[L001]** Wolman, Abel (1965). The Metabolism of Cities. *Scientific American*. https://doi.org/10.1038/scientificamerican0965-178(書誌のみ確認)
- **[L002]** Kennedy, Christopher; Cuddihy, John; Engel‐Yan, Joshua (2007). The Changing Metabolism of Cities. *Journal of Industrial Ecology*. https://doi.org/10.1162/jie.2007.1107(書誌のみ確認)
- **[L003]** Kennedy, C.; Pincetl, S.; Bunje, P. (2011). The study of urban metabolism and its applications to urban planning and design. *Environmental Pollution*. https://doi.org/10.1016/j.envpol.2010.10.022(書誌のみ確認)
- **[L004]** Kennedy, Christopher A.; Stewart, Iain; Facchini, Angelo; Cersosimo, Igor; Mele, Renata; Chen, Bin; Uda, Mariko; Kansal, Arun; Chiu, Anthony; Kim, Kwi-gon; Dubeux, Carolina; Lebre La Rovere, Emilio; Cunha, Bruno; Pincetl, Stephanie; Keirstead, James; Barles, Sabine; Pusaka, Semerdanta; Gunawan, Juniati; Adegbile, Michael; Nazariha, Mehrdad; Hoque, Shamsul; Marcotullio, Peter J.; González Otharán, Florencia; Genena, Tarek; Ibrahim, Nadine; Farooqui, Rizwan; Cervantes, Gemma; Sahin, Ahmet Duran (2015). Energy and material flows of megacities. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.1504315112(抄録確認)
- **[L005]** Frosch, Robert A.; Gallopoulos, Nicholas E. (1989). Strategies for Manufacturing. *Scientific American*. https://doi.org/10.1038/scientificamerican0989-144(書誌のみ確認)
- **[L007]** Leontief, Wassily W. (1936). Quantitative Input and Output Relations in the Economic Systems of the United States. *The Review of Economics and Statistics*. https://doi.org/10.2307/1927837(書誌のみ確認)
- **[L008]** Leontief, Wassily (1970). Environmental Repercussions and the Economic Structure: An Input-Output Approach. *The Review of Economics and Statistics*. https://doi.org/10.2307/1926294(書誌のみ確認)
- **[L009]** Miller, Ronald E.; Blair, Peter D. (2009). Input-Output Analysis. *Cambridge University Press*. https://doi.org/10.1017/CBO9780511626982(抄録確認)
- **[L010]** Hawkins, David; Simon, Herbert A. (1949). Note: Some Conditions of Macroeconomic Stability. *Econometrica*. https://doi.org/10.2307/1905526(書誌のみ確認)
- **[L011]** Timmer, Marcel P.; Dietzenbacher, Erik; Los, Bart; Stehrer, Robert; de Vries, Gaaitzen J. (2015). An Illustrated User Guide to the World Input–Output Database: the Case of Global Automotive Production. *Review of International Economics*. https://doi.org/10.1111/roie.12178(抄録確認)
- **[L012]** Stadler, Konstantin; Wood, Richard; Bulavskaya, Tatyana; Södersten, Carl‐Johan; Simas, Moana; Schmidt, Sarah; Usubiaga, Arkaitz; Acosta‐Fernández, José; Kuenen, Jeroen; Bruckner, Martin; Giljum, Stefan; Lutter, Stephan; Merciai, Stefano; Schmidt, Jannick H.; Theurl, Michaela C.; Plutzar, Christoph; Kastner, Thomas; Eisenmenger, Nina; Erb, Karl‐Heinz; de Koning, Arjan; Tukker, Arnold (2018). EXIOBASE 3: Developing a Time Series of Detailed Environmentally Extended Multi‐Regional Input‐Output Tables. *Journal of Industrial Ecology*. https://doi.org/10.1111/jiec.12715(抄録確認)
- **[L013]** Nakamura, Shinichiro; Kondo, Yasushi (2002). Input‐Output Analysis of Waste Management. *Journal of Industrial Ecology*. https://doi.org/10.1162/108819802320971632(書誌のみ確認)
- **[L014]** Chertow, Marian R. (2000). I NDUSTRIAL S YMBIOSIS : Literature and Taxonomy. *Annual Review of Energy and the Environment*. https://doi.org/10.1146/annurev.energy.25.1.313(抄録確認)
- **[L015]** Ehrenfeld, John; Gertler, Nicholas (1997). Industrial Ecology in Practice: The Evolution of Interdependence at Kalundborg. *Journal of Industrial Ecology*. https://doi.org/10.1162/jiec.1997.1.1.67(書誌のみ確認)
- **[L016]** Jacobsen, Noel Brings (2006). Industrial Symbiosis in Kalundborg, Denmark: A Quantitative Assessment of Economic and Environmental Aspects. *Journal of Industrial Ecology*. https://doi.org/10.1162/108819806775545411(書誌のみ確認)
- **[L018]** Haas, Willi; Krausmann, Fridolin; Wiedenhofer, Dominik; Heinz, Markus (2015). How Circular is the Global Economy?: An Assessment of Material Flows, Waste Production, and Recycling in the European Union and the World in 2005. *Journal of Industrial Ecology*. https://doi.org/10.1111/jiec.12244(抄録確認)
- **[L021]** Reck, Barbara K.; Graedel, T. E. (2012). Challenges in Metal Recycling. *Science*. https://doi.org/10.1126/science.1217501(抄録確認)
- **[L023]** Severinghaus, Jeffrey P.; Broecker, Wallace S.; Dempster, William F.; MacCallum, Taber; Wahlen, Martin (1994). Oxygen loss in biosphere 2. *Eos, Transactions American Geophysical Union*. https://doi.org/10.1029/94EO00285(抄録確認)
- **[L026]** Hendrickx, Larissa; De Wever, Heleen; Hermans, Veronik; Mastroleo, Felice; Morin, Nicolas; Wilmotte, Annick; Janssen, Paul; Mergeay, Max (2006). Microbial ecology of the closed artificial ecosystem MELiSSA (Micro-Ecological Life Support System Alternative): Reinventing and compartmentalizing the Earth's food and oxygen regeneration system for long-haul space exploration missions. *Research in Microbiology*. https://doi.org/10.1016/j.resmic.2005.06.014(書誌のみ確認)
- **[L027]** Wheeler, Raymond M. (2017). Agriculture for Space: People and Places Paving the Way. *Open Agriculture*. https://doi.org/10.1515/opag-2017-0002(抄録確認)
- **[L030]** Smith, Cameron M. (2014). Estimation of a genetically viable population for multigenerational interstellar voyaging: Review and data for project Hyperion. *Acta Astronautica*. https://doi.org/10.1016/j.actaastro.2013.12.013(書誌のみ確認)
- **[L031]** Salotti, Jean-Marc (2020). Minimum Number of Settlers for Survival on Another Planet. *Scientific Reports*. https://doi.org/10.1038/s41598-020-66740-0(抄録確認)
- **[L034]** Albert, Réka; Jeong, Hawoong; Barabási, Albert-László (2000). Error and attack tolerance of complex networks. *Nature*. https://doi.org/10.1038/35019019(書誌のみ確認)
- **[L035]** Buldyrev, Sergey V.; Parshani, Roni; Paul, Gerald; Stanley, H. Eugene; Havlin, Shlomo (2010). Catastrophic cascade of failures in interdependent networks. *Nature*. https://doi.org/10.1038/nature08932(書誌のみ確認)
- **[L036]** Callaway, Duncan S.; Newman, M. E. J.; Strogatz, Steven H.; Watts, Duncan J. (2000). Network Robustness and Fragility: Percolation on Random Graphs. *Physical Review Letters*. https://doi.org/10.1103/PhysRevLett.85.5468(抄録確認)
- **[L037]** Acemoglu, Daron; Carvalho, Vasco M.; Ozdaglar, Asuman; Tahbaz-Salehi, Alireza (2012). The Network Origins of Aggregate Fluctuations. *Econometrica*. https://doi.org/10.3982/ECTA9623(抄録確認)
- **[L038]** Hallegatte, Stéphane (2008). An Adaptive Regional Input‐Output Model and its Application to the Assessment of the Economic Cost of Katrina. *Risk Analysis*. https://doi.org/10.1111/j.1539-6924.2008.01046.x(抄録確認)
- **[L039]** Carvalho, Vasco M; Nirei, Makoto; Saito, Yukiko U; Tahbaz-Salehi, Alireza (2020). Supply Chain Disruptions: Evidence from the Great East Japan Earthquake*. *The Quarterly Journal of Economics*. https://doi.org/10.1093/qje/qjaa044(抄録確認)
- **[L047]** Mavrotas, George (2009). Effective implementation of the ε-constraint method in Multi-Objective Mathematical Programming problems. *Applied Mathematics and Computation*. https://doi.org/10.1016/j.amc.2009.03.037(書誌のみ確認)
- **[L048]** Huangfu, Q.; Hall, J. A. J. (2017). Parallelizing the dual revised simplex method. *Mathematical Programming Computation*. https://doi.org/10.1007/s12532-017-0130-5(抄録確認)
- **[L052]** Landauer, R. (1961). Irreversibility and Heat Generation in the Computing Process. *IBM Journal of Research and Development*. https://doi.org/10.1147/rd.53.0183(抄録確認)
- **[L053]** Flanner, Mark G. (2009). Integrating anthropogenic heat flux with global climate models. *Geophysical Research Letters*. https://doi.org/10.1029/2008GL036465(抄録確認)
- **[L056]** Asseng, Senthold; Guarin, Jose R.; Raman, Mahadev; Monje, Oscar; Kiss, Gregory; Despommier, Dickson D.; Meggers, Forrest M.; Gauthier, Paul P. G. (2020). Wheat yield potential in controlled-environment vertical farms. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.2002655117(抄録確認)
- **[L057]** Millward-Hopkins, Joel; Steinberger, Julia K.; Rao, Narasimha D.; Oswald, Yannick (2020). Providing decent living with minimum energy: A global scenario. *Global Environmental Change*. https://doi.org/10.1016/j.gloenvcha.2020.102168(抄録確認)
- **[L060]** Abdou, Mohamed; Riva, Marco; Ying, Alice; Day, Christian; Loarte, Alberto; Baylor, L.R.; Humrickhouse, Paul; Fuerst, Thomas F.; Cho, Seungyon (2020). Physics and technology considerations for the deuterium–tritium fuel cycle and conditions for tritium fuel self sufficiency. *Nuclear Fusion*. https://doi.org/10.1088/1741-4326/abbf35(抄録確認)
- **[L064]** Saltelli, Andrea; Annoni, Paola; Azzini, Ivano; Campolongo, Francesca; Ratto, Marco; Tarantola, Stefano (2010). Variance based sensitivity analysis of model output. Design and estimator for the total sensitivity index. *Computer Physics Communications*. https://doi.org/10.1016/j.cpc.2009.09.018(書誌のみ確認)
- **[L067]** Tröndle, Tim; Pfenninger, Stefan; Lilliestam, Johan (2019). Home-made or imported: On the possibility for renewable electricity autarky on all scales in Europe. *Energy Strategy Reviews*. https://doi.org/10.1016/j.esr.2019.100388(抄録確認)
- **[L070]** Haimes, Yacov Y.; Jiang, Pu (2001). Leontief-Based Model of Risk in Complex Interconnected Infrastructures. *Journal of Infrastructure Systems*. https://doi.org/10.1061/(ASCE)1076-0342(2001)7:1(1)(抄録確認)
- **[L071]** King, Nick; Jones, Aled (2021). An Analysis of the Potential for the Formation of ‘Nodes of Persisting Complexity’. *Sustainability*. https://doi.org/10.3390/su13158161(抄録確認)
- **[L072]** Boyd, Matt; Wilson, Nick (2022). Island refuges for surviving nuclear winter and other abrupt sunlight‐reducing catastrophes. *Risk Analysis*. https://doi.org/10.1111/risa.14072(抄録確認)
- **[L074]** Williams, David; Dake, Jason; Gentry, Gregory (2012). International Space Station Environmental Control and Life Support System Status for the Prior Year: 2010 - 2011. *42nd International Conference on Environmental Systems*. https://doi.org/10.2514/6.2012-3612(抄録確認)
- **[L075]** Balbi, Amedeo; Lingam, Manasvi (2025). Waste Heat and Habitability: Constraints from Technological Energy Consumption. *Astrobiology*. https://doi.org/10.1089/ast.2024.0082(抄録確認)
- **[L076]** Farges, Bérangère; Poughon, Laurent; Creuly, Catherine; Cornet, Jean-François; Dussap, Claude-Gilles; Lasseur, Christophe (2008). Dynamic Aspects and Controllability of the MELiSSA Project: A Bioregenerative System to Provide Life Support in Space. *Applied Biochemistry and Biotechnology*. https://doi.org/10.1007/s12010-008-8292-2(書誌のみ確認)
- **[L081]** Rudnick, R.L.; Gao, S. (2003). Composition of the Continental Crust. *Treatise on Geochemistry*. https://doi.org/10.1016/B0-08-043751-6/03016-4(書誌のみ確認)
