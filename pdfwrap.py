"""Run a figure script with two additions to Figure.savefig:
  1. every PNG is also saved as a vector PDF next to it;
  2. text-size floor: before saving, every visible text smaller than 7 pt at the printed width is enlarged to 7 pt.
     The printed width is the saved (tight) width, reduced to 190 mm (Elsevier double-column width) when wider, so a
     figure W mm wide needs text of at least 7 x W/190 pt in the file. Sub- and superscripts are drawn at 0.85
     (not 0.7) of the base size, and labels with them get a base size of 7/0.85 = 8.2 pt so that the scripts reach 7 pt.
     All entries of one legend get the same size. Repeated because larger text widens the figure."""
import sys, matplotlib
matplotlib.use('Agg')
import matplotlib.figure as mf
from matplotlib.text import Text
from matplotlib.legend import Legend
import matplotlib._mathtext as mt
SCRIPT = 0.85            # mathtext sub-/superscript size relative to the base size (matplotlib default 0.7)
mt.SHRINK_FACTOR = SCRIPT
MIN_PT, MAX_WIDTH_MM = 7.0, 190.0
_orig = mf.Figure.savefig

def req(t, need):
    # sub- and superscripts are drawn at SCRIPT x the base size, so a label with them needs a base size of 7/SCRIPT
    s = t.get_text()
    return need/SCRIPT if s.count('$') >= 2 and ('_' in s or '^' in s) else need

def text_floor(fig, kw):
    pad = kw.get('pad_inches', matplotlib.rcParams['savefig.pad_inches'])
    if not isinstance(pad, (int, float)): pad = 0.1
    for _ in range(8):
        fig.canvas.draw(); r = fig.canvas.get_renderer()
        if kw.get('bbox_inches') == 'tight': w_in = fig.get_tightbbox(r).width + 2*pad
        else: w_in = fig.get_figwidth()
        need = MIN_PT*max(1.0, w_in*25.4/MAX_WIDTH_MM)
        q = {t: req(t, need) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()}
        for lg in fig.findobj(Legend):            # one size for all entries of a legend
            ts = [t for t in lg.get_texts() if t in q]
            if ts:
                m = max(max(q[t] for t in ts), max(t.get_fontsize() for t in ts))
                for t in ts: q[t] = m
        small = list(q.items())
        small = [(t, q) for t, q in small if t.get_fontsize() < q - 1e-6]
        if not small: return need
        for t, q in small: t.set_fontsize(round(q + 0.05, 1))
    return need

def sv(self, fname, *a, **k):
    if isinstance(fname, str) and fname.endswith('.png'): text_floor(self, k)
    _orig(self, fname, *a, **k)
    if isinstance(fname, str) and fname.endswith('.png'):
        k2 = dict(k); k2.pop('dpi', None); _orig(self, fname[:-4] + '.pdf', *a, **k2)
mf.Figure.savefig = sv
script = sys.argv[1]; sys.argv = sys.argv[1:]
exec(compile(open(script, encoding='utf-8').read(), script, 'exec'), {'__name__': '__main__'})
