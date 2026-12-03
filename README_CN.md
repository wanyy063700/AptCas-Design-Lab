# AptCas Design Lab 1.0.0（正式发布）

[正式版本下载](https://github.com/wanyy063700/AptCas-Design-Lab/releases/tag/v1.0.0) · 作者：Youyang Wan、Zipei Huang。

## Docker 快速启动

```sh
docker pull ghcr.io/wanyy063700/aptcas-design-lab:1.0.0
docker run --rm -p 127.0.0.1:8765:8765 ghcr.io/wanyy063700/aptcas-design-lab:1.0.0
```

浏览器打开 http://127.0.0.1:8765 。镜像包含 ViennaRNA 2.7.2，已通过 AMD64/ARM64 构建和真实计算测试。镜像已发布；独立匿名下载验证见发布清单。关闭前请先导出结果，不要将服务端口直接暴露到公网。

## Python 网页版使用

软件作者：Youyang Wan、Zipei Huang。RC5 网页交互功能保留；以下操作方法继续适用。

在原有 Anaconda 环境进入新目录，运行 `python nar_browser.py` 或 `launch_browser.bat`。不需要重新安装已可用的 ViennaRNA。网页选择 ATP variants，选中 **Edit a reference window**，拖选参考 B 链 5–10 位，勾选 Mismatch，其他三类关闭，最多 2 处、Up to N，点击 Apply region，再 Preview count（154 条）。批大小 50 时四批分别为 50/50/50/4。结果表点击 Refine 直接继承原父链编辑与尾部，在原参考链坐标上继续设计。Offset 和 Reference 保留。插入坐标为间隙；直接参考窗模式的缺失/内环位置表示起点，严格区域限制使用 Refine 模式。导出历史后再关闭；当前历史最多 100 批或约 128 MiB，超过请使用桌面版。详细英文说明见 `docs/BROWSER_STUDIO_EN.md`。Windows 自动验收仍运行 `Run_All_Validation_Windows.bat`。

## 桌面版使用说明

正式版延续独立公开验证的设计，采用 ATP、OTA、凝血酶三个文献输入案例及固定种子的人工软件测试序列。人工序列没有真实靶标识别功能的声明。所有释放结果均为条件模型输出，不是实测结果。原项目数据与历史计算包保留在独立内部存档，不随本包发布。核心算法未进行2.0升级。

## 启动与验证

1. 解压到独立目录，在已安装 ViennaRNA 的原 Anaconda Prompt 中进入程序根目录。
2. `python desktop.py --version` 应返回 `1.0.0`。`python desktop.py` 或 `launch_desktop.bat` 启动中文主界面。
3. 在“项目预设”选 ATP 27 nt 并点击“载入所选预设”。人工测试序列 Synthetic 42/47 nt 只用于功能验证。自定义项目默认空白，不沿用文献 Kd。
4. 第二页设置参考窗口、错配、插入、删除或内环。也可打开“错位互补设计”，设置 Blocker 总长24、核心8–24、A起点1–0、双端分别扫描。允许忽略尾巴的局部 Kd 仅为参考。第三页核对单位、体积、盐浓度及模型判据。
5. 点击“生成并计算第一批”，候选页可以继续下一批、拖选编辑区域、优化父链、查看历史并导出。结果表中 NA 表示不可计算，不等于零。模型可行性上限不是实验上限。
6. 关闭前导出历史。重新打开软件后无法恢复旧批次迭代器。
7. `python desktop.py --english-labels` 启用英文预览，主要静态控件及 Offset 预览已英文化，部分动态提示、结果详情、其他选项及旧工具仍为中文。

## Windows 最终测试

在原 Anaconda Prompt 中执行 `Run_All_Validation_Windows.bat`（或 `python scripts/run_validation.py`）。仅在缺少 pytest 时执行 `python -m pip install -r requirements-test.txt`。脚本自动执行全部测试、公开案例独立数值验证、ViennaRNA自检及直接API对照、ATP真实引擎小批量计算，输出 `Windows_Validation_Results.zip`。不要重新安装已有可用的 ViennaRNA。请上传结果 ZIP，失败记录同样保留。实际 GUI 操作仍须人工检查。

NUPACK 继续禁用；不要求安装。许可文件、模型限制与发布前待办详见英文文档。源码和容器已发布，第三方许可和文献数据的具体使用范围见 LICENSE_STATUS.md 与 THIRD_PARTY_NOTICES.md。正式软件标签保持固定；永久归档 DOI 尚未注册。
