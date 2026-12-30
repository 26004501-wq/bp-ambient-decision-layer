# 公开代码仓库 + Zenodo 归档：作者执行清单

> 本目录已把「可上传的归档就绪包」备齐：代码清单、复现顺序、环境版本、元数据模板、
> 许可与校验和。**唯独真实 GitHub 仓库 URL、Zenodo DOI、作者姓名/邮箱必须由作者本人
> 在真实平台创建后回填**——本包不包含、也不伪造任何 URL、DOI、作者或邮箱。
> 这是解锁 TableS117 C10（目前为 partial / author-blocked）与 5+ 方法学期刊硬门槛的
> 最高杠杆动作，零新数据、零湿实验即可完成。

## 0. 为什么是最高杠杆

TableS117 C10（Code sharing）与 `reproducibility/README.md` 第 8 节、
`methods_manuscript.md` §9 Code availability 目前都写「public repository URL is
pending author deposition」。2026 年同类基准（Nie 2026 *Nat Commun*、Nakatsuka 2025
*Nat Commun*）均提供公开仓库 + Zenodo DOI 双归档；这是审稿人检查可复现性时的第一道
硬门槛，也是本稿「方法学/报告协议」定位下唯一能靠行政动作补齐的关键短板。

## 1. 上传前检查（作者执行，约 10 分钟）

1. **敏感信息扫描**：在待上传目录运行一次密钥/邮箱扫描，确认无 API key、token、
   私人邮箱、受控数据路径或本机绝对路径泄漏：
   ```bash
   grep -rniE "api[_-]?key|token|password|@gmail|@qq\.com|@163\.com|/Users/|C:/Users/" \
     03_pipeline reproducibility | head -50
   ```
   若命中，人工判断并清理（注意 NLP/统计语境中的 `token` 多为误报）。
2. **第三方依赖边界**：`03_pipeline/_deps/`（scCDC 上游）保留各自原始许可，
   **不纳入本 CC BY 4.0 授权**；`correctorCheck` 包为 GPL-3。建议在仓库 README
   顶部声明各组件许可，或按第 4 步统一改为 GPL-3。
3. **大文件排除**：只上传代码、元数据、小表与校验清单；不要把 ~28 GB 原始 GEO
   `*_RAW.tar`、本机结果副本或 `.workbuddy/` 内部目录放进仓库。建议 `.gitignore`：
   ```text
   *.tar *.gz *.zip *.h5 *.h5ad *.rds *.RData *.png *.pdf
   __pycache__/ *.pyc omnipathr-log/ .workbuddy/
   ```
   （如要随稿附少量关键表，可单独白名单 `05_report/tables/TableS13*`、
   `TableS49*`、`TableS84*`、`TableS85*`、`TableS117*`、`TableS120*`–`S124*`。）

## 2. 建 GitHub 仓库并上传

1. 在 GitHub 新建公开仓库（建议名 `bp-ambient-decision-layer`）， licence 选
   CC BY 4.0 或 GPL-3，与 `LICENSE` 一致。
2. 将 `03_pipeline/`（代码 + `correctorCheck/`）、`reproducibility/`（本目录全部文件）、
   `05_report/check_manuscript_numbers.py`、`05_report/validate_outputs.py` 及所选关键表
   推送至仓库根目录，保持 `reproducibility/README.md` 第 4 节的相对路径结构。
3. 复制仓库公开 URL（形如 `https://github.com/<user>/<repo>`）。

## 3. 用 Zenodo 生成 DOI（两种方式，推荐 A）

- **方式 A（自动，推荐）**：GitHub _settings → Integrations → Zenodo → 授权 →
  点击仓库右侧 Zenodo badge → 创建/发布 deposition。Zenodo 会自动打 tag 并签发
  version DOI 与 concept DOI。
- **方式 B（手动）**：登录 zenodo.org → New upload → 上传仓库 release 的 ZIP →
  填 `.zenodo.json` 中的字段 → Publish，获得 DOI（形如 `10.5281/zenodo.<digits>`）。

发布后下载 Zenodo 记录页的 citation，核对作者列表与标题。

## 4. 回填 4 处占位（缺一不可，且须保持一致）

| # | 文件 | 动作 |
|---|---|---|
| 1 | `reproducibility/CITATION.cff` | 替换 `authors` 占位；新增 `doi: 10.5281/zenodo.<digits>` 与 `repository-code: https://github.com/<user>/<repo>`；填 `preferred-citation.doi` |
| 2 | `reproducibility/.zenodo.json` | 替换 `creators.name`；在 `related_identifiers` 加入仓库 URL（`relation: isSupplementTo`） |
| 3 | `reproducibility/README.md` | 第 1 节 status 行、第 8 节 Contact 的 3 处 `[TO BE COMPLETED BY AUTHOR]` 替换为真实 URL / DOI / 通讯作者邮箱 |
| 4 | `05_report/tables/TableS117_benchmark_compliance.csv` | C10 行的 verdict 从 `partial` 改为 `met`，evidence 列填入真实仓库 URL + Zenodo DOI；同步 `methods_manuscript.md` §9 Code availability 与 `reproducibility/LICENSE` 版权持有人 |

回填后重新同步投稿包并重冻指纹（保持交付一致）：
```bash
python 03_pipeline/sync_submission_v15.py
python 05_report/check_manuscript_numbers.py
python 05_report/validate_outputs.py
```
（若需新指纹，基于 `03_pipeline/freeze_fingerprint_v6.py` 复制一份 v7 脚本，
输出 `input_fingerprint_v14.txt`，不要覆盖历史 `v13`。）

## 5. 验收标准

- [ ] GitHub 仓库公开可访问，代码与 `reproducibility/README.md` 第 4 节顺序一致
- [ ] Zenodo DOI 解析到实际存档，含 `CITATION.cff` 与 `LICENSE`
- [ ] TableS117 C10 = `met`，§9 与 reproducibility README 三处 URL/DOI 完全一致
- [ ] `check_manuscript_numbers.py` 全通过、投稿包 checksums 零失配
- [ ] 无残留 `[TO BE COMPLETED BY AUTHOR]` 占位字符串

完成后，本稿在「代码可得性」这一硬门槛上即与 Nie 2026 / Nakatsuka 2025 对齐。
