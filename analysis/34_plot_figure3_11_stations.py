from importlib import import_module
f=import_module('figure3_common')
f.FS['sig']=16; f.plt.rcParams['xtick.labelsize']=9
original_text=f.plt.Figure.text
def filtered_text(self, x, y, text, *args, **kwargs):
    if 'values are BH-adjusted' in text: return None
    return original_text(self, x, y, text, *args, **kwargs)
f.plt.Figure.text=filtered_text
f.make('treatments_only',stem=f.OUT/'fig3',formats=('png','pdf','tif'))




