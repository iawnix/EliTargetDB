# EliTargetDB Linux 原生部署与运维手册（免 Docker）

所有部署配置、安装、状态监控与卸载均集中于 `deploy/` 目录，**无需手动改写 systemd 或反向代理模板，也无需安装 Docker**：

```text
deploy/
├── config.env.example        # 统一配置模板（首次安装自动生成 deploy/config.env，已加入 .gitignore）
├── install.sh                # 一键安装（依赖 + 资产校验 + systemd + 隔离版 Caddy/Nginx）
├── uninstall.sh              # 对称安全卸载（按 .install_manifest 精准清理，零残留）
├── status.sh                 # 一键查看服务状态、SQLite 体积与 /api/v1/health
├── start_native.sh           # 前台/systemd 共用启动脚本（自动读取 deploy/config.env）
├── fetch_release_assets.sh   # 从 GitHub Releases 下载并 SHA-256 校验运行时数据包
├── elitargetdb.service       # systemd 加固模板（只读主库、1536M 内存上限、仅 data/submissions 可写）
├── Caddyfile                 # Caddy v2 自动 HTTPS 隔离配置模板
└── nginx.conf                # Nginx 限流 + 安全头隔离配置模板
```

---

## 1. 一键安装

```bash
git clone https://github.com/iawnix/EliTargetDB.git /opt/EliTargetDB
cd /opt/EliTargetDB

# 场景 A：本地 / 单机快速安装（自动拉取校验 Release 数据 + 创建 .venv + 生成 deploy/config.env）
./deploy/install.sh
./deploy/start_native.sh

# 场景 B：生产 Linux 服务器后台常驻（systemd 开机自启）
./deploy/install.sh --mode systemd

# 场景 C：生产服务器 + 域名自动 HTTPS（Caddy 或 Nginx，写入隔离片段，不覆盖主配置）
./deploy/install.sh --mode systemd --proxy caddy --domain elitargetdb.example.org
# 或使用 Nginx（随后运行 sudo certbot --nginx -d elitargetdb.example.org）
./deploy/install.sh --mode systemd --proxy nginx --domain elitargetdb.example.org

# 预先演练不改动系统（Dry Run）
./deploy/install.sh --dry-run --mode systemd --proxy caddy --domain elitargetdb.example.org
```

---

## 2. 统一配置管理（`deploy/config.env`）

所有运行参数均集中在 `deploy/config.env`（已加入 `.gitignore`，不会误传 GitHub）：

| 变量 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `ELITARGETDB_HOST` / `ELITARGETDB_PORT` | `127.0.0.1` / `8000` | 监听地址与端口（局域网直连可设为 `0.0.0.0`） |
| `ELITARGETDB_WORKERS` | `2` | Uvicorn 工作进程数 |
| `ELITARGETDB_PROXY` / `ELITARGETDB_DOMAIN` | `none` / 空 | 反向代理类型（`none` / `caddy` / `nginx`）与域名 |
| `ELITARGETDB_IMMUTABLE` | `1` | 只读不变模式打开主 SQLite，彻底消除并发锁 |
| `ELITARGETDB_SEARCH_RPM` / `ELITARGETDB_SUBMISSION_RPH` | `20` / `5` | 每 IP 检索限流（次/分）与投稿限流（次/小时） |
| `ELITARGETDB_CORS_ORIGINS` | `*` | 允许跨域来源（逗号分隔） |

修改 `deploy/config.env` 后，只需 `sudo systemctl restart elitargetdb` 即可生效。

---

## 3. 运行监控与数据升级

```bash
# 一键查看服务状态、数据库大小、投稿库与健康检查
./deploy/status.sh

# 实时查看日志
journalctl -u elitargetdb -f
```

- **社区投稿备份**：定期备份 `data/submissions/submissions.sqlite`。
- **数据版本升级**：运行 `ELITARGETDB_TAG=v2.x.x ./deploy/fetch_release_assets.sh && sudo systemctl restart elitargetdb`，全程不影响 `data/submissions/`。

---

## 4. 对称安全卸载（零残留）

`install.sh` 会自动生成 `deploy/.install_manifest` 记录所有写入的系统路径，`uninstall.sh` 据此精准清理，绝不误伤服务器其他服务：

```bash
# 默认卸载：停止并移除 systemd 服务 + EliTargetDB 专属 Nginx/Caddy 片段（安全保留 .venv、config.env 与投稿数据）
./deploy/uninstall.sh

# 同时清理 .venv 与本地 config.env
./deploy/uninstall.sh --remove-venv --remove-config

# 彻底清理（含删除 data/submissions，交互确认；加 -y 跳过确认）
./deploy/uninstall.sh --purge-all

# 预演卸载（不实际删除）
./deploy/uninstall.sh --dry-run --purge-all
```
