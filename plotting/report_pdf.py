"""Small A4 report builder for Kiste. Tables and text remain selectable in the PDF."""
from functools import lru_cache

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.textpath import TextToPath

INK = "#143449"
MUTED = "#496574"
TEAL = "#006c65"
LINE = "#cfdee1"
WARM = "#b93c1b"
WIDTH, HEIGHT = 595.28, 841.89
LEFT, RIGHT = 41, WIDTH-41


@lru_cache(maxsize=4096)
def text_width(text, size, weight="normal"):
    prop = FontProperties(family="DejaVu Sans", size=size, weight=weight)
    return TextToPath().get_text_width_height_descent(text, prop, ismath=False)[0]


class Book:
    def __init__(self, path, title):
        self.pdf = PdfPages(path, metadata={"Title": title, "Author": "Kiste"})
        self.title, self.page, self.fig = title, 0, None

    def close_page(self):
        if self.fig is not None:
            self.pdf.savefig(self.fig, dpi=185, facecolor="white")
            plt.close(self.fig)
            self.fig = None

    def __enter__(self):
        return self

    def __exit__(self, exc, value, tb):
        self.close_page()
        self.pdf.close()

    def text(self, x, y, text, size=10, color=INK, bold=False, align="left"):
        self.fig.text(x/WIDTH, 1-y/HEIGHT, text, size=size, va="top", ha=align, color=color,
                      weight="bold" if bold else "normal", family="DejaVu Sans")

    def rule(self, top):
        self.fig.add_artist(Line2D([LEFT/WIDTH,RIGHT/WIDTH], [1-top/HEIGHT]*2, lw=.65,
                                   color=LINE, transform=self.fig.transFigure))

    def start(self, part, title, lead):
        self.close_page()
        self.page += 1
        self.fig = plt.figure(figsize=(WIDTH/72,HEIGHT/72))
        self.text(LEFT, 29, "KISTE    /    SAPHIR", 8.5, TEAL, True)
        self.text(RIGHT, 29, part.upper(), 8.5, MUTED, True, "right")
        self.rule(48)
        self.text(LEFT, 65, title, min(21, 21*(RIGHT-LEFT)/max(text_width(title,21,"bold"),1)), INK, True)
        self.rule(797)
        self.text(LEFT, 807, self.title, 8, MUTED)
        self.text(RIGHT, 807, f"{self.page:02d}", 8, TEAL, True, "right")
        self.y = 102
        self.paragraph(lead, 10.6, INK)

    def paragraph(self, text, size=10, color=MUTED):
        line = []
        for word in text.split():
            if line and text_width(" ".join(line+[word]), size) > RIGHT-LEFT-3:
                self.text(LEFT, self.y, " ".join(line), size, color)
                self.y += 1.41*size
                line = []
            line.append(word)
        self.text(LEFT, self.y, " ".join(line), size, color)
        self.y += 1.41*size + 10
        if self.y > 805:
            raise ValueError(f"Page {self.page} overflows at {text[:50]}")

    def heading(self, text):
        self.y += 6
        self.text(LEFT, self.y, text, 12.5, TEAL, True)
        self.y += 23

    def table(self, headers, rows, first=.22, height=20, fontsize=9):
        """One label column, right-aligned numbers, and repeated header formatting."""
        width = RIGHT-LEFT
        col = width*(1-first)/(len(headers)-1)
        for i, row in enumerate([headers,*rows]):
            mark = row[0] in ("LIM2", "LIM2-UCC")
            fill = INK if i == 0 else "#e2f2ef" if mark else ("#f0f5f6" if i%2 else "#fbfcfc")
            self.fig.add_artist(Rectangle((LEFT/WIDTH,1-(self.y+height)/HEIGHT), width/WIDTH,
                                          height/HEIGHT, transform=self.fig.transFigure,
                                          facecolor=fill, lw=0, zorder=-1))
            for j, entry in enumerate(row):
                t = str(entry)
                bold = i == 0 or mark
                w = text_width(t, fontsize, "bold" if bold else "normal")
                available = width*first-12 if j==0 else col-6
                size = fontsize*min(1., available/max(w,1.))
                x = LEFT+6 if j==0 else LEFT+width*first+col*j-5
                self.text(x, self.y+(height-size)*.46, t, size, "white" if i==0 else INK,
                          bold, "left" if j==0 else "right")
            self.y += height
        self.y += 11

    def image(self, path, top, bottom):
        """Fit an existing Matplotlib plot within the page without cropping."""
        ax = self.fig.add_axes([LEFT/WIDTH, 1-bottom/HEIGHT, (RIGHT-LEFT)/WIDTH, (bottom-top)/HEIGHT])
        ax.imshow(plt.imread(path), aspect="equal", interpolation="hanning")
        ax.set_axis_off()

    def plate(self, part, title, lead, path, note):
        self.start(part, title, lead)
        self.image(path, self.y, 699)
        self.rule(707)
        self.y = 722
        self.paragraph(note, 9.6)

    def pair(self, part, title, lead, first, second, note):
        self.start(part, title, lead)
        mid = (self.y+725)/2
        self.image(first, self.y, mid-5)
        self.image(second, mid+5, 725)
        self.y = 738
        self.paragraph(note, 9.2)
