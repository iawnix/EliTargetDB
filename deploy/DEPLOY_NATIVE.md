# EliTargetDB Linux 原生部署指南（免 Docker · systemd + Caddy/Nginx）

本指南适用于任意主流 Linux 服务器（Ubuntu / Debian / Rocky / Alma / Fedora / CentOS），无需安装 Docker 或外部数据库，3 分钟即可完成公网 HTTPS 上线。

## 1. 准备代码与运行环境

假设部署目录为 `/opt/EliTargetDB`（也可以直接用你当前的项目目录）：

```bash
git clone https://github.com/iawnix/EliTargetDB.git /opt/EliTargetDB
cd /opt/EliTargetDB
chmod +x deploy/start_native.sh deploy/fetch_release_assets.sh deploy/uninstall_native.sh

# 一键下载并 SHA-256 校验 GitHub Release 中的 SQLite 主库、完整 release_v1 数据包与 315 个 PDB 受体结构
./deploy/fetch_release_assets.sh

# 首次创建 .venv 并安装 4 个轻量依赖（fastapi, uvicorn, pydantic, pyyaml, requests）
python3 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install fastapi "uvicorn[standard]" pydantic pyyaml requests

# 确保独立投稿数据目录存在
mkdir -p data/submissions

# 确认主库 FTS5 索引已就绪且为只读安全的 DELETE 模式
.venv/bin/python pipelines/12_build_search_indexes.py

# 运行全量 35 项测试（数据一致性 + REST API + 安全加固）
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -v
```

> **开发 / 临时测试启动**：直接执行 `./deploy/start_native.sh`（默认监听 `127.0.0.1:8000`；如需局域网直接访问可运行 `ELITARGETDB_HOST=0.0.0.0 ./deploy/start_native.sh`）。

---

## 2. 配置 `systemd` 后台常驻与开机自启

```bash
# 复制并自动替换当前部署路径与运行用户
sudo cp deploy/elitargetdb.service /etc/systemd/system/elitargetdb.service
sudo sed -i \
  -e "s|/opt/EliTargetDB|$(pwd)|g" \
  -e "s|User=elitargetdb|User=$(whoami)|g" \
  -e "s|Group=elitargetdb|Group=$(id -gn)|g" \
  /etc/systemd/system/elitargetdb.service

# 重载并启动服务
sudo systemctl daemon-reload
sudo systemctl enable --now elitargetdb

# 检查运行状态与日志
sudo systemctl status elitargetdb
journalctl -u elitargetdb -f
```

验证本机接口：
```bash
curl -s http://127.0.0.1:8000/api/v1/health
```

---

## 3. 配置公网域名与 HTTPS（二选一）

### 方式 A：Caddy（最省心，自动申请和续期 Let's Encrypt HTTPS 证书）
```bash
# 编辑 deploy/Caddyfile，把 elitargetdb.example.org 改为你的真实域名
sudo cp deploy/Caddyfile /etc/caddy/Caddyfile
sudo systemctl enable --now caddy
sudo systemctl reload caddy
```

### 方式 B：Nginx + Certbot（如果服务器已安装 Nginx）
```bash
# 编辑 deploy/nginx.conf，把 server_name 改为你的真实域名
sudo cp deploy/nginx.conf /etc/nginx/conf.d/elitargetdb.conf
sudo nginx -t && sudo systemctl reload nginx

# 一键申请免费 HTTPS 证书
sudo certbot --nginx -d elitargetdb.example.org
```

---

## 4. 日常运维与数据版本升级

- **备份社区投稿库**：定期备份 `data/submissions/submissions.sqlite`（例如每日 `cron` + `sqlite3 ... ".backup ..."`）。
- **无痛升级新版本数据库（如未来 v1.3）**：
  1. 在离线环境生成并验证好新的 `elitargetdb.sqlite`（务必运行 `pipelines/12_build_search_indexes.py` 切回 `DELETE` 模式）；
  2. 替换 `data/processed/elitargetdb.sqlite` 与 `data/release_v1/`；
  3. 执行 `sudo systemctl restart elitargetdb`，全程不影响 `data/submissions/submissions.sqlite`。

---

## 5. 安全卸载（Uninstall）

提供一键安全卸载脚本 [uninstall_native.sh](./uninstall_native.sh)，默认只停止并移除 `systemd` 服务，**安全保留源码与社区投稿数据**：

```bash
# 默认卸载：仅停止并删除 systemd 服务与残留 Uvicorn 进程（保留数据与 .venv）
./deploy/uninstall_native.sh

# 同时清理 Nginx 站点配置与 .venv
./deploy/uninstall_native.sh --remove-proxy --remove-venv

# 彻底清理（含删除 data/submissions，交互确认；加 -y 跳过确认）
./deploy/uninstall_native.sh --purge-all
```

