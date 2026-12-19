#!/usr/bin/env python3
"""Collect the final figures after revision and build one summary PDF (one figure per page, figure name on top).
Also writes two manuscript PDFs (main figures, supplementary figures), one figure per US Letter page.
Output: /data/shiting/paper_stuff/TFBS_database_tables_figures/figures/all_final_after_revision/"""
import glob, os, shutil, subprocess, sys

GS   = '/home/shitingl/localsoftware/ghostscript-9.50-linux-x86_64/gs-950-linux-x86_64'
CODE = os.path.dirname(os.path.abspath(__file__)) + '/'
FIG  = '/data/shiting/paper_stuff/TFBS_database_tables_figures/figures/'
OUT  = FIG + 'all_final_after_revision/'
FIGURES = ['Figure1', 'Figure2', 'Figure3', 'Figure4', 'FigureS1', 'FigureS2', 'FigureS3', 'FigureS4', 'FigureS5']
HEADER = 110   # pt, strip above each figure for its name


def run(args):
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit('FAILED: ' + ' '.join(args) + '\n' + r.stdout + r.stderr)
    return r.stdout


def page_size(pdf):
    out = run([GS, '-q', '-dNODISPLAY', '-dNOSAFER', '-c', '(%s) (r) file runpdfbegin 1 pdfgetpage /MediaBox get == quit' % pdf])
    return [float(v) for v in out.strip().strip('[]').split()][2:]


os.makedirs(OUT + 'code', exist_ok=True)
pages = []
for f in FIGURES:
    for ext in ('.pdf', '.png'):
        shutil.copy2(FIG + f + ext, OUT + f + ext)
    w, h = page_size(FIG + f + '.pdf')
    name = f.replace('FigureS', 'Supplementary Figure S').replace('Figure', 'Figure ', 1) if not f.startswith('FigureS') else 'Supplementary Figure ' + f[6:]
    page = OUT + '.page_' + f + '.pdf'
    size = max(40, round(w / 40))
    run([GS, '-q', '-dNOPAUSE', '-dBATCH', '-sDEVICE=pdfwrite', '-dCompatibilityLevel=1.5', '-dAutoRotatePages=/None',
         '-dDEVICEWIDTHPOINTS=%s' % w, '-dDEVICEHEIGHTPOINTS=%s' % (h + HEADER), '-dFIXEDMEDIA', '-sOutputFile=' + page,
         '-c', '<</EndPage {exch pop 2 lt {gsave /Helvetica-Bold findfont %d scalefont setfont 0 setgray 30 %s moveto (%s) show grestore true} {false} ifelse}>> setpagedevice'
         % (size, h + (HEADER - size * 0.7) / 2, name), '-f', FIG + f + '.pdf'])
    pages.append(page)
    print('%-24s %5.1f x %5.1f in' % (name, w / 72, h / 72))
run([GS, '-q', '-dNOPAUSE', '-dBATCH', '-sDEVICE=pdfwrite', '-dCompatibilityLevel=1.5', '-dAutoRotatePages=/None',
     '-sOutputFile=' + OUT + 'All_figures_after_revision_summary.pdf'] + pages)
for p in pages:
    os.remove(p)


def manuscript_pdf(figures, out):
    """One figure per US Letter page, scaled to fit inside the margins, figure name on top."""
    PW, PH, MARGIN, HEAD, SIZE = 612, 792, 36, 34, 14
    pages = []
    for f in figures:
        w, h = page_size(FIG + f + '.pdf')
        name = 'Supplementary Figure ' + f[6:] if f.startswith('FigureS') else f.replace('Figure', 'Figure ', 1)
        sc = min((PW - 2 * MARGIN) / w, (PH - 2 * MARGIN - HEAD) / h)
        page = OUT + '.letter_' + f + '.pdf'
        run([GS, '-q', '-dNOPAUSE', '-dBATCH', '-sDEVICE=pdfwrite', '-dCompatibilityLevel=1.5', '-dAutoRotatePages=/None',
             '-dDEVICEWIDTHPOINTS=%d' % PW, '-dDEVICEHEIGHTPOINTS=%d' % PH, '-dFIXEDMEDIA', '-sOutputFile=' + page,
             '-c', '<</BeginPage {pop %s %s translate %s %s scale} /EndPage {exch pop 2 lt {gsave initmatrix /Helvetica-Bold findfont %d scalefont setfont 0 setgray %d %d moveto (%s) show grestore true} {false} ifelse}>> setpagedevice'
             % ((PW - sc * w) / 2, PH - MARGIN - HEAD - sc * h, sc, sc, SIZE, MARGIN, PH - MARGIN - SIZE, name), '-f', FIG + f + '.pdf'])
        pages.append(page)
    run([GS, '-q', '-dNOPAUSE', '-dBATCH', '-sDEVICE=pdfwrite', '-dCompatibilityLevel=1.5', '-dAutoRotatePages=/None', '-sOutputFile=' + out] + pages)
    for p in pages:
        os.remove(p)
    print('manuscript:', out, '(%d pages)' % len(pages))


manuscript_pdf([f for f in FIGURES if not f.startswith('FigureS')], OUT + 'All_main_figures_manuscript.pdf')
manuscript_pdf([f for f in FIGURES if f.startswith('FigureS')], OUT + 'All_supplementary_figures_manuscript.pdf')
for f in sorted(glob.glob(CODE + 'Figure*.R')) + [CODE + 'All_figures_summary.py']:
    shutil.copy2(f, OUT + 'code/')
print('summary:', OUT + 'All_figures_after_revision_summary.pdf', '(%d pages)' % len(pages))
