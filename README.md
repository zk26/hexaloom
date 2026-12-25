# HexaLoom 六织码

**外面是大六边形，里面全是小六边形。** 全蜂窝几何的自研二维条码：外圈、定位标、数据格
全部由同一个尖顶六边形拼成，码面里没有圆形、没有方形、没有 QR 回字定位符。
自带 GF(2⁸) Reed-Solomon 纠错与 12 种对称解码。

- **在线生成**（官网，纯前端零依赖）：<https://zk26.github.io/hexaloom>
- **设计说明**：[设计说明.md](设计说明.md)

## 特性

| | |
|---|---|
| 全六边形几何 | 轴向坐标 `(q, r)` 蜂窝铺满，分离式蜂窝渲染，格格独立可辨 |
| RS 纠错 | RS(44, 32)，可纠 6 字节错误，纠正后伴随式硬校验防静默误纠 |
| 12 对称解码 | 三点仿射 + 6 旋转 × 2 手性遍历，CRC-6 与 RS 共同定朝向，任意旋转/翻面可读 |
| 退化鲁棒 | 模糊、噪声、侧向光照、缩放、透视、JPEG 55 压缩均实测通过 |
| 私有码制 | 不被原生相机/微信/支付宝识别，天然是一条私有数据通道 |

## 规格速览

- 蜂窝半径 `RING = 12`，共 469 格；数据 352 bit = 44 字节
- 有效载荷 32 字节（含 2 字节长度头 → 文本 ≤ 30 字节 UTF-8）
- 格式区 32 格双份备份 + CRC-6；4 种 axial 掩模自动择优

## 快速开始

```bash
pip install -r requirements.txt

# 编码（黑白 / 彩色）
python hexaloom.py "你的文本" -o code.png
python hexaloom.py "你的文本" -o code.png --theme jade --color

# 解码（自动识别任意旋转与镜像）
python hexaloom.py --decode code.png

# 完整自测（RS 注入纠错 + 三主题回环 + 14 种退化场景）
python hexaloom.py --selftest
```

主题可选 `jade` / `ink` / `neon`。

## 项目结构

```
hexaloom/
├── hexaloom.py            # 编解码核心 + CLI（numpy + opencv）
├── 设计说明.md             # 版式参数、编码/解码管线、改法
├── docs/                  # 生成官网（GitHub Pages 直接可用）
│   ├── index.html
│   ├── css/style.css
│   └── js/
│       ├── hexaloom.js    # JS 编码内核 + 六边形渲染（与 Python 位流一致）
│       └── app.js         # 生成器交互
└── .github/workflows/sync-release-gitee.yml   # Release 同步到 Gitee
```

## 前端引用

`docs/js/hexaloom.js` 无任何依赖，浏览器直接可用：

```html
<script src="docs/js/hexaloom.js"></script>
<canvas id="c"></canvas>
<script>
  const { bits, mask } = Hexaloom.encode("你的文本");
  Hexaloom.render(document.getElementById('c'), bits, mask,
                  { theme: 'jade', pixelSize: 880 });
</script>
```

## 发布与镜像

发布 GitHub Release 后，`sync-release-gitee` 工作流会自动把标题、说明与资产
镜像到 Gitee（`ikee002/hexaloom`）。需要在仓库 Secrets 配置 `GITEE_TOKEN`。

## 老前提

自研码制 = 自定义符号体系，手机原生相机、微信、支付宝都不会识别，只能由你自己的
解码端来读。反过来这也是它最实在的收益：码制本身就是一条私有数据通道。
