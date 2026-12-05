from importlib import import_module
f=import_module('figure3_common')
f.FS['sig']=16; f.plt.rcParams['xtick.labelsize']=9
original_text=f.plt.Figure.text
def filtered_text(self, x, y, text, *args, **kwargs):
    if 'values are BH-adjusted' in text: return None
    return original_text(self, x, y, text, *args, **kwargs)
f.plt.Figure.text=filtered_text
f.make('treatments_only',stem=f.OUT/'fig3_PS115-09',formats=('png','pdf','tif'))

# Scale the vector figure proportionally to fit portrait A4, without rasterizing.
import fitz
from PIL import Image
source = fitz.open(f.OUT / 'fig3_PS115-09.pdf')
rect = source[0].rect
scale = min(595.2756 / rect.width, 841.8898 / rect.height, 1)
document = fitz.open()
page = document.new_page(width=rect.width * scale, height=rect.height * scale)
page.show_pdf_page(page.rect, source, 0)
document.save(f.OUT / 'fig3_PS115-09_A4.pdf')
pix = page.get_pixmap(matrix=fitz.Matrix(300/72, 300/72), alpha=False)
pix.save(f.OUT / 'fig3_PS115-09_A4.png')
Image.open(f.OUT / 'fig3_PS115-09_A4.png').save(
    f.OUT / 'fig3_PS115-09_A4.tif', compression='tiff_lzw', dpi=(300, 300))
document.close()
source.close()




