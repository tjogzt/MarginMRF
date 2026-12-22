# RUN_REPORT — TASK006 / EXP006 HER2ST real-data pilot — BLOCKED at decryption

- Date: 2026-12-20 (Asia/Shanghai)
- Task file: docs/tasks/TASK006_exp006_her2st_pilot.md
- Status: BLOCKED in Step 1/2 — the three approved files downloaded and md5-verified, but meta.zip and spot-selections.zip cannot be decrypted with the password published in the Zenodo record description. No modelling or evaluation was performed.
- Model: DeepSeek Flash (deepseek-flash)
- DSH version: 0.3.0-rc.4
- Permission preset actual: danger-full-access; approval prompts disabled; standing user waiver applies
- Platform: macOS 27.2.1 (26B131), arm64

## 1. 中文摘要（blocker）

TASK006 的下载步骤已完成并核对成功，但**在解密阶段 blocker stop**：Zenodo record 4751624 描述中给出的唯一密码可以解开 count-matrices.zip（36 个 gzip 均有效），却不能解开 meta.zip 或 spot-selections.zip。

- 三个 approved 文件均已下载到 data/raw/HER2ST/，md5 与 Zenodo metadata/用户提供值完全吻合。
- count-matrices.zip 可解；36 个 count-matrix .tsv.gz 全部通过 gzip test。
- meta.zip 和 spot-selections.zip 是 WinZip AES-256；用同一枚 description 密码计算 PBKDF2-HMAC-SHA1 的 2-byte password verification 值不匹配，HMAC-SHA1 认证码也不匹配。7z（17.05）和 bsdtar 3.7.7 都报 wrong password/Incorrect passphrase；Python zipfile 只到 “unsupported compression method 99”。
- 所以我不能获得 pathologist labels 和 spot-selection，无法执行 Step 2 盘点中的 label categories、Step 4 annotated evaluation，也无法完成目标中的 aniso/iso boundary AUC、paired difference、worst section。未用任何替代来源绕过（不允许额外网络内容）。
- 需要 lead：确认 meta.zip / spot-selections.zip 的正确密码，或说明 description 中密码的适用版本/来源。拿到正确密码后我会从解密步骤继续并更新本 RUN_REPORT。

## 2. 已完成的下载 provenance

- 授权：用户在本会话明确批准仅从 Zenodo record 4751624 下载 count-matrices.zip、meta.zip、spot-selections.zip 到 data/raw/HER2ST/；不下载 images.zip、code.zip 或其它内容。
- Zenodo record: 4751624；DOI 10.5281/zenodo.4751624；licence CC BY 4.0。
- 下载日期: 2026-12-20。
- 源 DOI: 10.1038/s41467-021-26271-2 (Andersson et al., Nat Commun 2021).

| file | bytes | md5 | md5 match |
| --- | ---: | --- | --- |
| data/raw/HER2ST/count-matrices.zip | 37242266 | d0dd522b61892435d21ac437af289ae5 | yes |
| data/raw/HER2ST/meta.zip | 62598 | 57d358398d7f8cc1410398aa032ff029 | yes |
| data/raw/HER2ST/spot-selections.zip | 212185 | edd47d57c97d9563ca9f3ccc70767c7b | yes |

- 只使用 Zenodo API / record page 获取 metadata 与 description。未访问其它网络内容，未下载 images.zip 或 code.zip。
- 解压口令仅在内存中使用；没有写入任何项目文件或本报告，也没有在这里打印。
- 未安装任何 package（检查过现存 cryptography 45.0.3 用于验证，不需要新安装）。

## 3. 解密证据与 blocker 细节

- count-matrices.zip：WinZip AES-256（method 99），PBKDF2-HMAC-SHA1 1000 iterations 的 password-verification 两字节与 description token 匹配，HMAC 也匹配；7z x 成功，data/raw/HER2ST/count-matrices/ 有 36 个 A1.tsv.gz ... H3.tsv.gz，全部 gzip -t 通过。
- meta.zip：8 个 labeled coordinate TSV 全部 WinZip AES-256（vendor AE，strength 3）。同一 description password 的 PBKDF2 password-verification 不匹配（False）、HMAC 不匹配；7z 报 wrong password，bsdtar 报 Incorrect passphrase。 
- spot-selections.zip：36 个 selection TSV；同 same password 的 password-verification 也不匹配（False）。
- 我只检查了本 record 的 v3.0 description（唯一16字符的密码 token）和旧版 record 3957257 的描述（旧版没有公开密码）。case/substring/single-edit 变体也没有得到可通过 HMAC 验证的候选。
- 失败解压留下的 meta TSV 是 0-byte 或损坏的（例如 A1_labeled_coordinates.tsv 0 bytes）；它们不是可用数据，绝不能用于后续建模。如需清理请批准删除；我尚未删除任何文件。
- 没有写入任何数据到 results/，没有生成 EXP006 config/script/metrics；没有改 EXP001–EXP005；results/OUTPUT_MANIFEST.csv 仍是 34 行且 all valid。

## 4. 等待 lead 的决定

1. 请确认 meta.zip 和 spot-selections.zip 的正确解密口令（若与 description token 不同），或给出正确来源。
2. 拿到后可继续的步骤：数据盘点（labels/spot selection/coordinates）→ 预注册 marker panel → 预处理 → 36×2 模型 → annotated boundary AUC → 图与 EXP006 RUN_REPORT。
3. 是否批准删除失败的 0-byte meta 残留文件（我不会在未获批准时删除）。

本报告为 BLOCKED 状态；未完成 TASK006，不得报告成功或 headline AUC/tau 数字。
