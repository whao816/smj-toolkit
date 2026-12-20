# smj-toolkit 0.5.0

单分子结输运工作流与离线分析工具。Python ≥ 3.10，命令和导入名为 `smj`。
提供 FHI-aims/AITRANSS 和 SIESTA/TranSIESTA/TBtrans 接口，不提供求解器、
基组、赝势、真实计算结果或集群账号。请使用自己有权使用的输入。

## 离线起步

在源码目录的新虚拟环境中运行：

```shell
python -m pip install ".[all]"
smj --version
smj verify --metamorphic
smj contacts plan -c docs/examples/aims-poses/smj.yaml --poses docs/examples/aims-poses/poses.yaml --out poses
python -m pytest -q
```

最小安装用 `python -m pip install .`；绘图和 NetCDF 读取分别需要 `plot` 和 `siesta` 扩展。
示例是手写的合成几何，输出 `poses/poses.json` 只描述单侧初始候选，不提交作业，
不是弛豫后的双侧接触或实验电导。`verify` 检查软件，不认证外部输入、集群或物理收敛。

## 分析已有结果

依次用 `smj response --help`、`smj series --help`、`smj features --help`、
`smj evidence --help` 和 `smj analysis-report --help` 查看输入、窗口和输出约定。
示例：`smj response RUN --out analysis`，其中 `RUN` 是自己的已采集运行目录。
报告需显式清单及来源摘要；分享前检查路径、作业号、结构和数据权限。

温度及化学势扫描基于已有透射谱，不能替代偏压或门控自洽计算。
不同接触或协议的比值不能解释成纯异构体差异。谱峰谷、PDOS 和自旋证据不自动给出
干涉机制。机械通过不等于科学确认；缺失证据仍为 `partial` 或 `inconclusive`。

## 从旧安装迁移

* **新建虚拟环境**。旧包的同名版本、缓存和历史目录不能证明内容一致，按发布者
  独立提供的摘要核对。保留旧环境、输入、原始结果和校验记录，勿原位覆盖。
* `cluster.host` 仅用于连接，不再根据名称选择硬件。旧环境若依赖单 GPU 站点策略，
  在 `siesta` 下显式设置 `resource_profile: single-gpu`。只有 `cluster.gres: "gpu:1"`、
  未指定或 4 个进程、未复用且没有固定几何的结弛豫，才默认用 4 进程 ELPA GPU；
  其他 CPU 阶段默认紧凑绑定。`resource_profile: standard` 不做该自动切换。
  `siesta.stage_resources` 的显式阶段设置优先。可能误选求解器时会拒绝隐式选择。
  显式策略记录生效资源，旧缓存可能不再匹配；不要手改指纹强行复用。
* 需要库电极时显式设置 `electrode.library_dir` 或 `SMJ_ELECTRODE_LIBRARY`；
  不再猜测远程路径。指定目录无效时不从其他本地安装静默取代。
* 声子热导需自备 `lead_fc.json`（`smj.lead_fc.v1`、`eV/Ang^2`、矩阵 SHA-256）
  及同目录 `lead_fc.npy`。用 `smj lead-fc --source DIR --show` 核对，
  `smj lead-fc --source DIR --export NEW_DIR` 复制到空目录，再指定 `thermal.lead_fc: DIR`。
  `auto` 只查已有安装位置，缺失时停止，不下载、不补算。摘要不能证明体相模型与器件匹配。
* 未包含内部历史夹具模块。接口与数值判据以本版代码和合成回归为准。不提供生产数据或验证结论。

## 源码核验

`PUBLIC.sha256` 列出源码包构建输入，不是数字签名。用经独立确认的提交号与树号运行
`python scripts/check_release.py tree --expected-commit COMMIT --expected-tree TREE`。
在干净的 Git 检出执行 `python scripts/gen_junction_provenance.py --check`、
`python scripts/build_wheel.py --check --sdist` 和 `python scripts/check_release.py dist`。
工作流只做验证，不签发标签、不上传安装包。代码许可和来源说明见 `LICENSE`、`NOTICE.md`。
