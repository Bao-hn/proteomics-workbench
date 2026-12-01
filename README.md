# proteomics-workbench

An R Shiny app for cleaning, exploring, and visualizing proteomics data.

## 运行示例

在 RStudio 打开项目根目录，在 Console 中运行以下命令。首次运行示例脚本需要联网下载 DEP 的 UbiLength 数据。

```r
install.packages(c("shiny", "plotly", "readxl", "htmltools"))
source("scripts/prepare_example_data.R")
shiny::runApp(".")
```

在 App 左侧选择 **宽表＋样本信息表**。从项目的 `data/example/` 文件夹上传 `protein_quantification.csv` 到蛋白定量表入口，再上传 `sample_metadata.csv` 到样本信息表入口。样本质控页应显示 12 个样本，每个样本有 3,006 条蛋白组记录。进入基因丰度页搜索 `RBM47`，可以核对样本 `Ubi4_1` 的上传值 35,787,000。

## 导入自己的数据

四个入口均支持 CSV、TSV 和 XLSX。文本文件请使用 UTF-8 编码。上传 Excel 后，在对应入口选择工作表。首行应为列名，每一列使用唯一名称。

| 手头的数据 | 在 App 中的操作 |
| --- | --- |
| 蛋白定量宽表和样本信息表 | 选择宽表模式。映射蛋白编号、基因名及样本表的编号、分组和重复编号。按实际列名选择 MaxQuant LFQ 前缀或样本编号，并核对样本匹配预览。 |
| 每行一个样本、每列一个蛋白的宽表 | 选择样本行宽表，指定样本编号、分组和一个或多个蛋白测量列。末尾有说明时，可指定忽略行数（按移除空行后的行数计算）。 |
| 已整理好的蛋白丰度长表 | 选择标准长表。将六列映射到 protein_id、gene_name、sample_id、condition、replicate、intensity。每行代表一个蛋白组在一个样本中的观测值。 |
| 已计算的差异分析结果 | 在火山图页单独上传。映射 condition_A、condition_B、protein_id、log2FC，以及 p_value 或 padj 中至少一项。核对预览后点击确认映射，再选择比较组和显著性指标。log2FC 正值表示 A 相对 B 升高。 |

## 查看与导出

样本质控页分别统计正值、零值、负值和缺失值，可下载整理后的长表和样本质控表。基因丰度页根据上传值的实际尺度选择是否取 log2。对于未经对数转换的值，选择取 log2 绘图时仅绘制正值，下方明细表保留上传值。火山图使用所选比较组的差异结果，页面显示实际绘制和跳过的记录数。

## 用公开 Excel 验证样本行宽表

下载 [Debernardi 等人的原始补充表](https://doi.org/10.1371/journal.pmed.1003489.s009)，选择样本行宽表，上传 Excel 并选择工作表 `SAMPLES`。

1. 样本编号选 `Sample ID`，分组选以 `Diagnosis` 开头的列，勾选使用表头分组名称。
2. 测量列选 `LYVE1 ng/ml`、`REG1B ng/ml`、`TFF1 ng/ml`。这份文件末尾有五行说明，在末尾说明行数中填 5。
3. 在基因丰度页选择 LYVE1，按上传值绘图。预期绘制 590 条，纵轴单位为 ng/ml。样本 S1 属于 Control 组，浓度为 0.8932192 ng/ml。

三个指标共生成 1,770 条记录。可在样本质控页下载长表，再通过标准长表入口重新导入。
