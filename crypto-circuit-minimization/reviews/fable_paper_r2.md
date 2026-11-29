# Round-2 终审：`crypto_circuit_minimization` v3（`54cbeaf`）

## 1. 评分与结论

| 目标 | 分数 | 结论 |
|---|---|---|
| ePrint / arXiv | **7.5 / 10** | **CONDITIONAL-GO**：今天不能原样上传，修完下面 A1–A5（约 1–2 小时纯文字和打包工作）即可 |
| TCHES / CiC | **4.5 / 10** | **NO-GO**：缺综合工具对照、独立证明检查，且增量贡献仍只有 43/47 个 AND（约 0.2%） |

R1 的头号阻断项（摘要第一个数字 21,899 是 `INCOMPLETE`）已解除。剩下的是表述、可追溯性和证据打包问题，没有发现数字错误。

## 2. v3 修复审计

**已核对一致的部分**
- 四个 Fixed-IV 证书（21,899 / 22,366 / 21,942 / 21,961）：状态 `UNIVERSALLY_EQUIVALENT`，义务数 17,429 / 17,459 / 17,461 / 17,461，`rejected_cut_pairs` 为 0，所有批次 UNSAT 且 `cnf_audit` 为真，256 个输出全覆盖。
- 我检查的 5 个 SHA 证书（上述四个加 Variable-IV 22,270）：电路解压后的哈希与证书匹配，BDD 归约数等于义务数。
- 归因链与算术：443+18+25+0、315+19+27+1、360/382 门、29/38 深度、91%/87%、结论中的 43/46 与 0/1、CCS 差值 373 和 2、M(18)≤102、2,040、667/742 向量，全部正确。
- 两个严格四指标支配点逐坐标成立；表 2、表 4、表 5 与 `evidence.json` 一致。
- `verify_all_records.py` 通过（76 条记录，0 失败）；`check_sources.py` 报告 0 个未定义引用；隐私扫描 0 命中。
- 对称前沿展开的代码（`src/formal_equiv_cec.py:425-452`）只删除割点、从不新增，方向上是可靠的。
- `a21943 / 111,216 G` 在摘要、表 3、表 4、§5 中均如实标为 `INCOMPLETE`。

**仍存在的问题（按严重度）**

- **A1 负对照证据不完整，且 SHA 对照很弱。**
  - Keccak 和 Ascon 对照在包里没有记录，`evidence.json` 里只有哈希；只有 SHA 对照有文件。论文却写 "The saved controls"。
  - SHA 对照翻转的是第 71 行的 `t63`，CNF 只有 9 个变量、22 个子句，`bdd_reductions` 为空。它没有触及 v3 新增的 BDD 和前沿展开路径，"production negative control" 言过其实。
- **A2 `111,357 G` 是摘要头条，但正文没有它的四维指标，也没有构造说明。**
  - 表 3 的 Fixed "gate objective" 行仍是未认证的 111,216；(21,961, 1,604, 111,357, 5,024) 只出现在 `evidence.json`。
  - 证书显示它来自 `ripple-flat` 策略，论文从未定义这个策略。
  - "certified minimum-gate" 容易被读成最优性声明，应改为 "smallest certified total-gate artifact"。
- **A3 检查器溯源有断层。**
  - `proof_provenance.json` 里有三个不同的检查器哈希。Fixed-IV 证书由 `0feb41…` 生成，打包的检查器是 `7e1da5…`（我确认 `src/formal_equiv_cec.py` 的哈希就是它）。
  - `independent_replay` 为 false；`BUILD.txt` 仍写 "V2 build" 和 "has NOT been run for v2"。
  - 证书内部不含检查器哈希，绑定只靠这个旁路文件。论文只说 "replay commands in BUILD.txt"，应明说打包的检查器从未重放过这些证明。
  - 该文件的 `fixed6_status: INCOMPLETE` 是聚合值，会让人误以为四个证书都未完成。
- **A4 元数据与正文矛盾。** Fixed-IV 证书的 `proof_trust` 写的是 "Kissat exit 20 plus independent CNF audit"，没提 ROBDD；正文第 166 行说 ROBDD 对 SHA 证明 "essential"，证书里也确实有 17,429 条 BDD 归约。需要统一这个字符串。
- **A5 文字与格式硬伤。**
  - `\author{}` 和 `\date{}` 为空。
  - 第 32 行引号未闭合（` ``non-dominated within the audited corpus exclusively`）。
  - 第 65 行有两个连续的 "and"。
  - 第 187 行的 "v2 21,942-AND" 是内部版本号，它其实就是消融基线，应直接这么叫。
  - 第 232 行 "this snapshot has not been published" 不能出现在公开稿里，应换成仓库 URL 加 commit。
  - 摘要约 260 词，R1 要求约 150 词，未改。
- **A6 `y133` 没有根因说明。** 论文称前沿展开解决了单侧割问题，但同一机制下主输出 `y133` 仍然是 BDD 不匹配（不是超时），正文一句解释都没有。包里另有两个未提及的 `INCOMPLETE` 证书（a49175、a50318）。至少加一句 "原因未定位，不排除检查器不完备"。
- **A7 证据可追溯性小缺口。**
  - `poly19` 的 111/560/13 点在正文声称 "non-dominated"，但不在 `evidence.json` 和表 5 里（电路已打包，主校验通过）；那句话也没写明是 n=19。
  - 表 1 的 Fixed "Gate objective" 列用的是未认证电路，没有标注。
- **A8 引用。**
  - `cenk2009` 的链接指向作者主页，应换成 DOI。
  - `kissat` 引的是 2021 年的描述，实际用的是 4.0.4。
  - `bristol` 只署了 Smart 一人。
  - 提到了 mockturtle 但没有引用；Testa 等人后续的 DATE 2020 工具箱论文也应补上。
  - `jean2026` 和 `zhang2023` 的 ePrint 编号我没有联网核对，提交前请点一下链接。

**我没有做的事**：没有重跑 SAT/BDD 证明（每个约 10 分钟），没有逐行比对 `ablation.json` 与 `metrics.tex`，没有联网核查参考文献。

## 3. 最高回报的三个最终动作

1. **ePrint 前必须做：修 A1–A5。**
   - 把 Keccak/Ascon 对照记录打进包，或把正文改成 "1 saved, 2 hash-only"。
   - 增加一个落在深层加法锥内、会触发 BDD 路径的 SHA 变异对照。
   - 表 3 加 111,357 那一行，并用一句话说明 `flat` 策略。
   - 补作者和日期、修引号、删 "v2"、换掉 "not published"、统一 `proof_trust`、更新 `BUILD.txt`。
2. **ePrint 前强烈建议做：用打包的检查器（`7e1da5…`）重放至少 21,899 这一个证明，并让 Kissat 输出 DRAT，用 `drat-trim` 检查。**
   - 137 个批次每个约 0.1 秒，DRAT 成本很低。
   - 这一步同时消除 A3 的溯源断层和 "no DRAT checker" 这条免责声明。
   - 做完后 ePrint 分数可到 8.5 以上；它也是 TCHES 的必要条件。
3. **TCHES/CiC 必须做、ePrint 可选：ABC/mockturtle 对照。**
   - 对 NIST 电路和你的 21,899 电路各跑一遍 XAG 乘法复杂度重写。
   - 如果工具一下午就能从 NIST 降到 21,9xx 以下，43 个 AND 的贡献就不成立；如果降不到，这反而是最强的卖点。
   - 修复 `y133` 和给 NIST `usnistgov/Circuits` 提 PR 都排在这之后：前者只影响一个非头条变体，后者是发表后的事。

`reviews/fable_paper_r2.md` 已有一个未跟踪的同名文件，我没有覆盖它；工作区与开始时一致。
