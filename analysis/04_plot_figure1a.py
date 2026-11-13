"""
将 metadata.csv 中的采样点绘制到 IBCAO v5.2 水深图上。

- 极射投影 (EPSG:3996)，叠加经纬度网格 + 坐标轴标注经纬度
- 点形状按 Gear 区分，颜色按 Habitat 固定色
- 每个 Station 只标注一次，连接线拉远避免堆积
- 缓冲区 100 km

用法:
    python analysis/04_plot_figure1a.py --bathymetry /path/to/ibcao.tiff
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.lines import Line2D
import rasterio
from pyproj import Transformer

# ============================================================
# 配置
# ============================================================
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--bathymetry',type=Path,required=True,help='IBCAO v5.2 200m GeoTIFF; not bundled in Git')
args=parser.parse_args()
HERE=Path(__file__).resolve().parent
IBCAO_FILE=args.bathymetry.resolve()
if not IBCAO_FILE.is_file():raise FileNotFoundError(IBCAO_FILE)
METADATA_FILE=HERE/'reference_inputs/geochemistry/metadata.csv'
OUTPUT_DIR=HERE.parent/'figures'
OUTPUT_DIR.mkdir(parents=True,exist_ok=True)
OUTPUT_PNG=OUTPUT_DIR/'fig1_a.png'
OUTPUT_PDF=OUTPUT_DIR/'fig1_a.pdf'

FONTSIZE = 24
LABEL_FONTSIZE = 14
BUFFER_KM = 50

# 全局字体 + PDF 输出设置
plt.rcParams["font.family"] = "Arial"
plt.rcParams["pdf.fonttype"] = 42       # TrueType 嵌入，文字保持为完整字符串
plt.rcParams["ps.fonttype"] = 42        # PS 同样

HABITAT_COLORS = {
    "deep sea": "#7B2D8E",
    "shelf":    "#C0392B",
    "coast":    "#E67E22",
}

GEAR_MARKERS = {
    "multicorer":      "s",
    "gravity corer":   "D",
    "box corer":       "o",
    "no gear":         "^",
}

# ============================================================
# 辅助
# ============================================================
def find_col(cols, keywords):
    for col in cols:
        low = col.lower()
        if all(kw.lower() in low for kw in keywords):
            return col
    raise KeyError(f"找不到包含 {keywords} 的列名，可用列: {list(cols)}")

# ============================================================
# 1. 读取 IBCAO
# ============================================================
print("读取 IBCAO 元数据...")
with rasterio.open(IBCAO_FILE) as src:
    ibcao_shape = src.shape
    ibcao_transform = src.transform
    ibcao_crs = src.crs

# ============================================================
# 2. 读取 metadata
# ============================================================
print("读取 metadata...")
df = pd.read_csv(METADATA_FILE, encoding="gbk")

col_lat = find_col(df.columns, ["lat"])
col_lon = find_col(df.columns, ["lon"])
col_station = find_col(df.columns, ["station"])
col_gear = find_col(df.columns, ["gear"])
col_habitat = find_col(df.columns, ["habitat"])
col_subregion = find_col(df.columns, ["subregion"])

df.rename(columns={
    col_lat: "lat", col_lon: "lon",
    col_station: "station", col_gear: "gear",
    col_habitat: "habitat",
    col_subregion: "subregion",
}, inplace=True)

for c in ["lat", "lon"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

df_plot = df.dropna(subset=["lat", "lon"]).copy()
df_plot = df_plot[df_plot["station"].notna() & (df_plot["station"] != "")]
df_plot["gear"] = df_plot["gear"].fillna("no gear")

# 坐标转换器
trans_to_proj = Transformer.from_crs("EPSG:4326", ibcao_crs)
trans_to_geo  = Transformer.from_crs(ibcao_crs, "EPSG:4326")

# 经度是 °W，转换为 °E（取负）
lons_east = -df_plot["lon"].values
xs, ys = trans_to_proj.transform(df_plot["lat"].values, lons_east)
df_plot["x"] = xs
df_plot["y"] = ys

print(f"  有效采样点: {len(df_plot)}")

# ============================================================
# 3. 裁剪窗口 (100 km 缓冲)
# ============================================================
buf = BUFFER_KM * 1000
x_min_pt, x_max_pt = xs.min() - buf, xs.max() + buf
y_min_pt, y_max_pt = ys.min() - buf, ys.max() + buf

xform = ibcao_transform
col_start = max(int((x_min_pt - xform.c) / xform.a) - 1, 0)
col_end   = min(int((x_max_pt - xform.c) / xform.a) + 2, ibcao_shape[1])
row_start = max(int((y_max_pt - xform.f) / xform.e) + 2, 0)
row_end   = min(int((y_min_pt - xform.f) / xform.e) - 1, ibcao_shape[0])

print(f"  窗口: {row_end-row_start} × {col_end-col_start} px")

with rasterio.open(IBCAO_FILE) as src:
    win = rasterio.windows.Window(col_start, row_start,
                                  col_end - col_start, row_end - row_start)
    data = src.read(1, window=win)

win_x_min = xform.c + col_start * xform.a
win_x_max = xform.c + col_end   * xform.a
win_y_max = xform.f + row_start * xform.e
win_y_min = xform.f + row_end   * xform.e
window_extent = [win_x_min, win_x_max, win_y_min, win_y_max]

bathy = np.where(data >= 0, np.nan, -data).astype(np.float32)
land = np.where(data >= 0, 1, np.nan).astype(np.float32)

# ============================================================
# 4. 唯一 station（拉远偏移）
# ============================================================
stations_unique = (
    df_plot.groupby("station")
    .agg(x=("x", "first"), y=("y", "first"),
         habitat=("habitat", "first"))
    .reset_index()
)

for h in df_plot["habitat"].unique():
    if h not in HABITAT_COLORS:
        HABITAT_COLORS[h] = "#888888"

# 短标签：只保留 station 后缀
def short_label(full):
    return full.replace("PS115-", "")

# 标注偏移量 (投影米) — 默认近贴，仅密集区稍拉远
LABEL_OFFSETS_M = {
    # Coastal C01-C06 密集
    "PS115-C01": (-15000,  25000),
    "PS115-C02": (-20000, -12000),
    "PS115-C03": ( 20000, -15000),
    "PS115-C04": (-18000, -25000),
    "PS115-C05": ( 15000, -15000),
    "PS115-C06": (-25000,   8000),
    # Fram Strait: 16 和 22 几乎同点，一左一右
    "PS115-16":  (-12000,  15000),
    "PS115-17":  ( 12000,  12000),
    "PS115-18":  (-15000,  15000),
    "PS115-19":  ( 15000,   6000),
    "PS115-22":  ( 12000,  20000),
    "PS115-26":  ( 15000, -15000),
}
FALLBACK_OFFSET = (12000, 10000)

# Subregion 中心坐标 (EPSG:3996)
subregion_centers = (
    df_plot.groupby("subregion")
    .agg(x=("x", "mean"), y=("y", "mean"))
    .reset_index()
)

# ============================================================
# 5. 经纬度网格
# ============================================================
def make_graticule(lat_range, lon_range, step_lat=1.0, step_lon=None):
    if step_lon is None:
        step_lon = step_lat
    lines_lat, lines_lon = [], []
    n_pts = 200

    lat_vals = np.arange(
        np.ceil(lat_range[0] / step_lat) * step_lat,
        np.floor(lat_range[1] / step_lat) * step_lat + step_lat / 2, step_lat,
    )
    for lat in lat_vals:
        lons = np.linspace(lon_range[0], lon_range[1], n_pts)
        lines_lat.append((np.full(n_pts, lat), lons))

    lon_vals = np.arange(
        np.ceil(lon_range[0] / step_lon) * step_lon,
        np.floor(lon_range[1] / step_lon) * step_lon + step_lon / 2, step_lon,
    )
    for lon in lon_vals:
        lats = np.linspace(lat_range[0], lat_range[1], n_pts)
        lines_lon.append((lats, np.full(n_pts, lon)))

    return lines_lat, lines_lon, lat_vals, lon_vals

# 窗口经纬度范围
# 四个角全部纳入，避免极射投影中两角遗漏经/纬度极值
_ll = trans_to_geo.transform(win_x_min, win_y_min)
_lr = trans_to_geo.transform(win_x_max, win_y_min)
_ul = trans_to_geo.transform(win_x_min, win_y_max)
_ur = trans_to_geo.transform(win_x_max, win_y_max)
lons_corners = [float(c[1]) for c in (_ll, _lr, _ul, _ur)]
lats_corners = [float(c[0]) for c in (_ll, _lr, _ul, _ur)]
lat_range = (min(lats_corners), max(lats_corners))
lon_range = (min(lons_corners), max(lons_corners))

lat_span = lat_range[1] - lat_range[0]
lon_span = lon_range[1] - lon_range[0]
step_lat = 2.0 if lat_span > 10 else (1.0 if lat_span > 3 else 0.5)
step_lon = 5.0 if lon_span > 25 else (3.0 if lon_span > 12 else 2.0)

lines_lat, lines_lon, lat_vals, lon_vals = (
    make_graticule(lat_range, lon_range, step_lat=step_lat, step_lon=step_lon)
)

# ============================================================
# 6. 坐标轴刻度：在投影后的图边上采样，反算经纬度
# ============================================================
lat_ticks = lat_vals
lon_ticks = lon_vals

N_SAMPLE = 500

# --- y 轴（左侧）：在 x = win_x_min 边上采样反算纬度 ---
y_sample = np.linspace(win_y_min, win_y_max, N_SAMPLE)
x_left = np.full(N_SAMPLE, win_x_min)
lat_left, _lon_left = trans_to_geo.transform(x_left, y_sample)

y_tick_positions = []
y_tick_labels = []
for lat in lat_ticks:
    idx = np.argmin(np.abs(np.array(lat_left) - lat))
    py = y_sample[idx]
    y_tick_positions.append(py)
    y_tick_labels.append(f"{lat:.0f}°N")

# --- x 轴（底部）：在 y = win_y_min 边上采样反算经度 ---
x_sample_bottom = np.linspace(win_x_min, win_x_max, N_SAMPLE)
y_bottom = np.full(N_SAMPLE, win_y_min)
_lat_bottom, lon_bottom = trans_to_geo.transform(x_sample_bottom, y_bottom)

# --- x 轴（顶部）：在 y = win_y_max 边上采样反算经度 ---
x_sample_top = np.linspace(win_x_min, win_x_max, N_SAMPLE)
y_top = np.full(N_SAMPLE, win_y_max)
_lat_top, lon_top = trans_to_geo.transform(x_sample_top, y_top)

# 底部边线覆盖的经度范围
lon_bottom_min, lon_bottom_max = float(lon_bottom.min()), float(lon_bottom.max())

x_tick_positions = []
x_tick_labels = []
x_tick_top_positions = []
x_tick_top_labels = []

for lon in lon_ticks:
    if lon < 0:
        label = f"{-lon:.0f}°W"
    elif lon > 0:
        label = f"{lon:.0f}°E"
    else:
        label = "0°"

    if lon_bottom_min <= lon <= lon_bottom_max:
        idx = np.argmin(np.abs(np.array(lon_bottom) - lon))
        x_tick_positions.append(x_sample_bottom[idx])
        x_tick_labels.append(label)
    else:
        idx = np.argmin(np.abs(np.array(lon_top) - lon))
        x_tick_top_positions.append(x_sample_top[idx])
        x_tick_top_labels.append(label)

# ============================================================
# 7. 绘图
# ============================================================
print("绘制地图...")
dpi = 150
w_km = (win_x_max - win_x_min) / 1000
h_km = (win_y_max - win_y_min) / 1000
asp = h_km / w_km
fig_w = 12
fig_h = max(8, fig_w * asp * 1.05)
fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=dpi)

# --- 背景：海洋（自定义蓝 → 青渐变） ---
bathy_cmap = LinearSegmentedColormap.from_list(
    "bathy", ["#4eced3", "#324a7d"]
)
im = ax.imshow(
    bathy, extent=window_extent, origin="upper",
    cmap=bathy_cmap, aspect="equal",
)
# --- 陆地：灰色覆盖 ---
ax.imshow(
    land, extent=window_extent, origin="upper",
    cmap=ListedColormap(["#A9A9A9"]), aspect="equal",
)
# 水深色条：缩小放右上角
cbar = fig.colorbar(
    im, ax=ax, shrink=0.35, pad=0.02,
    location="right", anchor=(1.0, 1.0),
)
cbar.set_label("Water depth (m)", fontsize=FONTSIZE - 2)
cbar.ax.tick_params(labelsize=FONTSIZE - 4)
cbar.ax.invert_yaxis()  # 深水在下，浅水在上

# --- 经纬度网格线 ---
for lats, lons in lines_lat + lines_lon:
    gx, gy = trans_to_proj.transform(lats, lons)
    ax.plot(gx, gy, color="black", linewidth=0.3, alpha=0.35,
            linestyle="-", zorder=2)

# --- 采样点 ---
for _, row in df_plot.iterrows():
    ax.scatter(
        row["x"], row["y"],
        marker=GEAR_MARKERS.get(row["gear"], "*"),
        s=500,
        c=HABITAT_COLORS.get(row["habitat"], "#888888"),
        edgecolors="black", linewidths=1.5,
        zorder=5,
    )

# --- 标注 + 长连接线 ---
for _, row in stations_unique.iterrows():
    st = row["station"]
    px, py = row["x"], row["y"]
    ox, oy = LABEL_OFFSETS_M.get(st, FALLBACK_OFFSET)
    lx, ly = px + ox, py + oy

    ax.plot(
        [px, lx], [py, ly],
        color="black", linewidth=1.8, linestyle="-", alpha=0.7, zorder=3,
        clip_on=False,
    )
    ax.annotate(
        st,
        xy=(lx, ly),
        fontsize=LABEL_FONTSIZE,
        color="black",
        ha="left" if ox > 0 else "right",
        va="bottom" if oy > 0 else "top",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                  edgecolor="gray", alpha=0.9),
        zorder=7,
        clip_on=False,
    )

# --- Subregion 标注（白色半透明大字，位于点位聚集区中心） ---
for _, sr in subregion_centers.iterrows():
    ax.text(
        sr["x"], sr["y"], sr["subregion"],
        fontsize=32, color="white", alpha=0.75,
        ha="center", va="center", fontweight="bold",
        zorder=4,
    )

# --- 图例 ---
habitat_handles = [
    Line2D([0], [0], marker="o", color="w",
           markerfacecolor=c, markersize=16,
           label=n, markeredgecolor="black", markeredgewidth=1)
    for n, c in HABITAT_COLORS.items()
]
leg1 = ax.legend(handles=habitat_handles, title="Habitat",
                 fontsize=FONTSIZE, title_fontsize=FONTSIZE + 2,
                 framealpha=0.9, loc="lower left", markerscale=1.2)
ax.add_artist(leg1)

gear_handles = [
    Line2D([0], [0], marker=m, color="w",
           markerfacecolor="black", markersize=16,
           label=n, markeredgecolor="black", markeredgewidth=1)
    for n, m in GEAR_MARKERS.items()
]
ax.legend(handles=gear_handles, title="Gear",
          fontsize=FONTSIZE, title_fontsize=FONTSIZE + 2,
          framealpha=0.9, loc="lower right", markerscale=1.2)

# --- 坐标轴：经纬度标注 ---
# 底部 x 轴
ax.set_xticks(x_tick_positions)
ax.set_xticklabels(x_tick_labels, fontsize=FONTSIZE)

# 顶部：从顶部边线穿出的经线，用 text 标注
for px, label in zip(x_tick_top_positions, x_tick_top_labels):
    ax.text(px, win_y_max, f" {label} ", fontsize=FONTSIZE,
            ha="center", va="bottom", clip_on=False,
            bbox=dict(boxstyle="square,pad=0", facecolor="white",
                      edgecolor="none", alpha=0.85))

# 左侧 y 轴（纬度）
ax.set_yticks(y_tick_positions)
ax.set_yticklabels(y_tick_labels, fontsize=FONTSIZE)
ax.set_xlabel("Longitude", fontsize=FONTSIZE)
ax.set_ylabel("Latitude", fontsize=FONTSIZE)

ax.grid(False)
ax.set_xlim(window_extent[0], window_extent[1])
ax.set_ylim(window_extent[2], window_extent[3])

# --- 比例尺 ---
scale_km = 100  # 100 km
x_range = window_extent[1] - window_extent[0]
margin = x_range * 0.08
bar_x0 = window_extent[1] - margin - scale_km * 1000
bar_x1 = window_extent[1] - margin
bar_y = window_extent[2] + (window_extent[3] - window_extent[2]) * 0.06

ax.plot([bar_x0, bar_x1], [bar_y, bar_y], color="black", linewidth=4,
        solid_capstyle="butt", clip_on=False)
ax.text((bar_x0 + bar_x1) / 2, bar_y + (window_extent[3] - window_extent[2]) * 0.02,
        f"{scale_km} km", fontsize=FONTSIZE - 2, ha="center", va="bottom")

# ============================================================
# 8. 保存
# ============================================================
fig.tight_layout()
fig.savefig(OUTPUT_PNG, dpi=200, bbox_inches="tight")
fig.savefig(OUTPUT_PDF, dpi=200, bbox_inches="tight")
print(f"已保存: {OUTPUT_PNG}")
print(f"已保存: {OUTPUT_PDF}")
plt.close(fig)
