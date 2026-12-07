"""Static figure export for the CTS slide deck (VZ-06, PRD FR-44, NFR-07).

Renders every dashboard view for every molecule (with the dashboard's default
ansatz and scan point) and saves each chart as a PNG (and, with --html, an
interactive offline HTML copy of each Plotly chart: ~4.5 MB each because it
embeds plotly.js, so don't commit those). The figures are captured from the
views' own Plotly objects, not re-plotted from separate code, so a slide and
its on-dashboard counterpart show the same data.

Every exported figure carries the same honest-framing text as its page: the
dashboard-wide FRAMING_NOTE (viz/framing.py) and, for the accuracy-gap view,
that molecule's comparison-report `note` (PRD §9.2). The text is drawn onto
the image itself, so a screenshot of a slide still carries it.

PNGs are drawn with matplotlib (already pinned in requirements.txt), so no
extra image-export package or network access is needed. Runs without
PySCF/Qiskit as long as viz/assets/ is up to date (python -m viz.offline_assets).

    python -m viz.export_figures                    # PNGs -> docs/figures/cts/
    python -m viz.export_figures --html --out /tmp/figs   # plus interactive HTML
"""

import argparse
import json
import logging
import re
import textwrap
from contextlib import contextmanager
from pathlib import Path

from viz.data import REPO_ROOT, list_ansatzes, list_molecules, load_scan_data
from viz.framing import FRAMING_NOTE

DEFAULT_OUT = REPO_ROOT / "docs" / "figures" / "cts"
NOTE_WRAP = 125  # characters per line of the notes block
SYMBOLS = {"circle": "o", "x": "x", "square": "s", "diamond": "D", "triangle-up": "^",
           "triangle-down": "v", "cross": "P", "star": "*"}
DASHES = {"solid": "-", "dash": "--", "dot": ":", "dashdot": "-.", "longdash": "--"}


# --- which notes each page shows ------------------------------------------------------

def notes_for(render, data, molecule, ansatz):
    """The honest-framing text the dashboard shows on this page, in display order."""
    from viz.views.accuracy_gap import build_accuracy_gap_data
    from viz.views.accuracy_gap import render as accuracy_gap

    notes = [FRAMING_NOTE]
    if render is accuracy_gap:
        row = build_accuracy_gap_data(data, molecule, ansatz)["summary_row"]
        if row and row.get("note"):
            notes.append(f"Comparison report note ({molecule}): {row['note']}")
    return notes


# --- capture the views' own figures ---------------------------------------------------

@contextmanager
def _capture():
    """Record st.plotly_chart / st.image calls instead of drawing them."""
    import streamlit as st

    captured = []
    originals = st.plotly_chart, st.image, st.caption
    st.plotly_chart = lambda fig, *a, **k: captured.append(("plotly", fig))
    st.image = lambda image, *a, **k: captured.append(("image", image))

    def caption(body, *a, **k):
        captured.append(("caption", str(body)))
        return originals[2](body, *a, **k)

    st.caption = caption
    try:
        yield captured
    finally:
        st.plotly_chart, st.image, st.caption = originals


def _quiet_streamlit():
    """Views run outside `streamlit run` here; silence its 'no ScriptRunContext' warnings."""
    try:
        from streamlit.logger import set_log_level

        set_log_level("error")
    except Exception:  # noqa: BLE001 -- best effort, cosmetic only
        pass
    for name in list(logging.root.manager.loggerDict):
        if name.startswith("streamlit"):
            logging.getLogger(name).setLevel(logging.ERROR)


# --- Plotly -> matplotlib (the subset the views use) -----------------------------------

def _text(value):
    if value is None:
        return ""
    value = re.sub(r"<br\s*/?>", "\n", str(value))
    return re.sub(r"<[^>]+>", "", value)


def _color(value):
    if not isinstance(value, str) or not value:
        return None
    m = re.match(r"rgba?\(([^)]*)\)", value.replace(" ", ""))
    if m:
        parts = [float(p) for p in m.group(1).split(",")]
        rgb = [p / 255 for p in parts[:3]]
        return tuple(rgb + ([parts[3]] if len(parts) > 3 else []))
    return value


def _first(value):
    if isinstance(value, (list, tuple)):
        return value[0] if value else None
    return value


def _floats(values):
    return [float("nan") if v is None else v for v in values]


def _scatter(ax, tr):
    mode = tr.mode or "lines+markers"
    y = _floats(list(tr.y)) if tr.y is not None else []
    x = list(tr.x) if tr.x is not None else list(range(1, len(y) + 1))
    color = _color(tr.line.color) or _color(_first(tr.marker.color))
    symbol = str(_first(tr.marker.symbol) or "circle").replace("-open", "")
    ax.plot(x, y,
            linestyle=DASHES.get(tr.line.dash or "solid", "-") if "lines" in mode else "none",
            marker=SYMBOLS.get(symbol, "o") if "markers" in mode else None,
            markersize=7 if "markers" in mode else None,
            color=color, label=_text(tr.name) if tr.name and tr.showlegend is not False else None)
    if "text" in mode and tr.text is not None:
        labels = [tr.text] * len(x) if isinstance(tr.text, str) else list(tr.text)
        for xi, yi, label in zip(x, y, labels):
            ax.annotate(_text(label), (xi, yi), textcoords="offset points", xytext=(0, 7),
                        ha="center", fontsize=8)


def _scatter3d(ax, tr):
    mode = tr.mode or "lines+markers"
    x, y, z = list(tr.x), list(tr.y), list(tr.z)
    label = _text(tr.name) if tr.name and tr.showlegend is not False else None
    if "lines" in mode:
        ax.plot(x, y, z, color=_color(tr.line.color) or "#868e96",
                linewidth=(tr.line.width or 2) / 2, label=label)
        label = None
    if "markers" in mode:
        size = _first(tr.marker.size) or 10
        ax.scatter(x, y, z, s=(size * 1.6) ** 2, c=_color(_first(tr.marker.color)) or "#ff922b",
                   edgecolors="#212529", linewidths=0.8, depthshade=False, label=label)
    if "text" in mode and tr.text is not None:
        labels = [tr.text] * len(x) if isinstance(tr.text, str) else list(tr.text)
        for xi, yi, zi, t in zip(x, y, z, labels):
            ax.text(xi, yi, zi, _text(t), ha="center", va="center", fontsize=9)


def _is_paper(ref):
    return ref is not None and ("paper" in ref or "domain" in ref)


def _decorate_2d(ax, layout):
    from matplotlib.transforms import blended_transform_factory

    ax.set_xlabel(_text(layout.xaxis.title.text))
    ax.set_ylabel(_text(layout.yaxis.title.text))
    if layout.xaxis.type == "log":
        ax.set_xscale("log")
    if layout.yaxis.type == "log":
        ax.set_yscale("log")
    for shape in layout.shapes or []:
        if shape.type != "line":
            continue
        style = dict(color=_color(shape.line.color) or "gray",
                     linestyle=DASHES.get(shape.line.dash or "solid", "-"), linewidth=1)
        if shape.y0 == shape.y1 and _is_paper(shape.xref):
            ax.axhline(shape.y0, **style)
        elif shape.x0 == shape.x1 and _is_paper(shape.yref):
            ax.axvline(shape.x0, **style)
    for ann in layout.annotations or []:
        transform = blended_transform_factory(
            ax.transAxes if _is_paper(ann.xref) else ax.transData,
            ax.transAxes if _is_paper(ann.yref) else ax.transData)
        bbox = None
        if ann.bgcolor:
            bbox = dict(facecolor=_color(ann.bgcolor), edgecolor=_color(ann.bordercolor) or "none",
                        boxstyle="round,pad=0.3")
        ax.text(ann.x if ann.x is not None else 0.5, ann.y if ann.y is not None else 0.5,
                _text(ann.text), transform=transform, fontsize=8, bbox=bbox,
                color=_color(ann.font.color) if ann.font and ann.font.color else None,
                ha={"left": "left", "right": "right"}.get(ann.xanchor, "center"),
                va={"top": "top", "bottom": "bottom"}.get(ann.yanchor, "center"), clip_on=False)


def _add_notes(fig, notes):
    """Draw each note as its own text block along the bottom of the figure."""
    wrapped = ["\n".join(textwrap.wrap(note, NOTE_WRAP)) for note in notes]
    line_h = 0.026
    heights = [line_h * (w.count("\n") + 1) + 0.012 for w in wrapped]
    fig.subplots_adjust(bottom=0.12 + sum(heights), top=0.9)
    y = sum(heights) + 0.01
    for w, h in zip(wrapped, heights):
        fig.text(0.012, y, w, fontsize=8.5, va="top", ha="left", color="#212529")
        y -= h


def plotly_to_matplotlib(plotly_fig, notes, title):
    """A matplotlib copy of a Plotly figure (scatter/scatter3d/bar), with `notes` drawn on it."""
    import matplotlib.pyplot as plt

    traces = [t for t in plotly_fig.data if t.visible is not False]
    is_3d = any(t.type == "scatter3d" for t in traces)
    fig = plt.figure(figsize=(11, 6.5))
    ax = fig.add_subplot(111, projection="3d" if is_3d else None)
    for tr in traces:
        if tr.type == "scatter3d":
            _scatter3d(ax, tr)
        elif tr.type in ("scatter", "scattergl"):
            _scatter(ax, tr)
        elif tr.type == "bar":
            ax.bar(list(tr.x), _floats(list(tr.y)), label=_text(tr.name) or None)
    if is_3d:
        ax.set_axis_off()
        ax.set_box_aspect((1, 1, 1))
    else:
        _decorate_2d(ax, plotly_fig.layout)
        ax.grid(alpha=0.3)
    ax.set_title(_text(plotly_fig.layout.title.text) or title, loc="left", fontsize=11)
    if not is_3d and any(h.get_label() and not h.get_label().startswith("_")
                         for h in ax.get_legend_handles_labels()[0]):
        ax.legend(fontsize=8, loc="best")
    _add_notes(fig, notes)
    return fig


def image_with_notes(image_bytes, notes, title, subtitle=""):
    """A PNG from the dashboard (e.g. the ansatz circuit drawing) with `notes` drawn under it.
    `subtitle` carries the captions the dashboard shows with the image (e.g. that a long
    circuit is truncated), so the slide doesn't look like more than it is."""
    import io

    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt

    img = mpimg.imread(io.BytesIO(image_bytes), format="png")
    fig = plt.figure(figsize=(11, 6.5))
    ax = fig.add_subplot(111)
    ax.imshow(img)
    ax.set_axis_off()
    ax.set_title(title + (f"\n{subtitle}" if subtitle else ""), loc="left", fontsize=11)
    _add_notes(fig, notes)
    return fig


def _with_notes_html(plotly_fig, notes):
    fig = plotly_fig.__class__(plotly_fig)  # copy, leave the view's figure alone
    text = "<br>".join("<br>".join(textwrap.wrap(n, NOTE_WRAP)) for n in notes)
    lines = text.count("<br>") + 1
    fig.add_annotation(text=text, xref="paper", yref="paper", x=0, y=0, yshift=-60,
                       xanchor="left", yanchor="top", showarrow=False, align="left",
                       font=dict(size=11))
    fig.update_layout(margin=dict(b=90 + 16 * lines))
    return fig


def _slug(text):
    return re.sub(r"[^a-z0-9]+", "_", str(text).lower()).strip("_")


# --- export ---------------------------------------------------------------------------

def export_figures(out_dir=DEFAULT_OUT, data=None, dpi=150, html=False):
    """Export every view's figures for every molecule; returns the manifest (also saved)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from viz.views import VIEWS

    _quiet_streamlit()  # after the views import streamlit, so its loggers exist
    data = data if data is not None else load_scan_data()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for molecule in list_molecules(data):
        ansatzes = list_ansatzes(data, molecule)
        ansatz = ansatzes[0] if ansatzes else None  # the dashboard's default selection
        for view, render in VIEWS.items():
            logging.disable(logging.WARNING)  # bare-mode "missing ScriptRunContext" noise
            try:
                with _capture() as captured:
                    render(data, molecule, ansatz)
            finally:
                logging.disable(logging.NOTSET)
            notes = notes_for(render, data, molecule, ansatz)
            figures = [(i, kind, obj) for i, (kind, obj) in enumerate(captured) if kind != "caption"]
            for n, (i, kind, obj) in enumerate(figures, start=1):
                stem = f"{_slug(molecule)}__{_slug(view)}" + (f"__{n}" if len(figures) > 1 else "")
                title = f"{molecule} · {view}" + (f" · {ansatz}" if ansatz else "")
                if kind == "plotly":
                    fig = plotly_to_matplotlib(obj, notes, title)
                    if html:
                        _with_notes_html(obj, notes).write_html(out / f"{stem}.html",
                                                                include_plotlyjs=True)
                elif isinstance(obj, (bytes, bytearray)):
                    after = [o for k, o in captured[i + 1:] if k == "caption"]
                    fig = image_with_notes(bytes(obj), notes, title, subtitle=" ".join(after))
                else:
                    continue
                drawn = [" ".join(t.get_text().split()) for t in fig.texts]
                fig.savefig(out / f"{stem}.png", dpi=dpi)
                plt.close(fig)
                manifest.append({"file": f"{stem}.png", "molecule": molecule, "ansatz": ansatz,
                                 "view": view, "notes": notes, "drawn_text": drawn})
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False),
                                       encoding="utf-8")
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    parser.add_argument("--dpi", type=int, default=150)
    parser.add_argument("--html", action="store_true",
                        help="also write interactive offline HTML (large; don't commit)")
    args = parser.parse_args(argv)
    manifest = export_figures(args.out, dpi=args.dpi, html=args.html)
    print(f"Exported {len(manifest)} figures to {args.out} (see manifest.json)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
