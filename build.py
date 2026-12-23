"""Compile public LaTeX sources with Tectonic and rebuild the static catalog."""
import argparse
import hashlib
from datetime import date
from html import escape
import json
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def compile_paper(slug, offline):
    with tempfile.TemporaryDirectory() as out:
        flags = ['--only-cached'] if offline else []
        subprocess.run(['tectonic', *flags, '--outdir', out, 'main.tex'],
                       cwd=ROOT/'papers'/slug, check=True)
        target = ROOT/'docs/pdf'/f'{slug}.pdf'
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(Path(out)/'main.pdf', target)


DOCS = ROOT / 'docs'
REPO = 'https://github.com/smallyunet/papers'
SITE = 'https://smallyunet.github.io/papers/'


def catalog():
    entries = json.loads((ROOT/'catalog.json').read_text(encoding='utf-8'))
    seen = set()
    for paper in entries:
        slug = paper['slug']
        if not re.fullmatch('[a-z0-9-]+', slug) or slug in seen:
            raise ValueError(slug)
        seen.add(slug)
        if date.fromisoformat(paper['revision']) < date.fromisoformat(paper['date']):
            raise ValueError(slug)
        tex = (ROOT/'papers'/slug/'main.tex').read_text(encoding='utf-8')
        paper['title'] = re.search(r'pdftitle=\{([^}]+)\}', tex).group(1)
    return sorted(entries, key=lambda x: x['date'], reverse=True)


def page(entries, zh):
    def tr(cn, en):
        return cn if zh else en

    lang = tr('zh-CN', 'en')
    heading = tr('研究论文', 'Working papers')
    topics = {'all': tr('全部', 'All'), 'dca': tr('定投与回测', 'DCA & backtests'),
              'funding': tr('资金费率', 'Funding rates')}
    filters = []
    for topic, label in topics.items():
        count = sum(topic in ('all', p['topic']) for p in entries)
        pressed = 'true' if topic == 'all' else 'false'
        filters.append(f'<button value="{topic}" aria-pressed="{pressed}">{label}<span class="number">{count}</span></button>')
    rows = []
    for p in entries:
        slug = p['slug']
        pdf = f'pdf/{slug}.pdf'
        title, *sub = re.split(r': |(?<=\?) ', p['title'], maxsplit=1)
        subtitle = tr(p['zh'], sub[0] if sub else '')
        summary = p[tr('summary_zh', 'summary_en')]
        rows.append(f'''<article id="{slug}" data-topic="{p['topic']}">
  <a class="preview" href="{pdf}"><img src="previews/{slug}.png" width="340" height="480" alt="{escape(title)} (PDF)"></a>
  <div>
    <div class="by"><time datetime="{p['date']}">{p['date']}</time><span class="tag">{escape(topics[p['topic']])}</span><span>{tr("修订于", "Revised")} {p['revision']} · {p['pages']} {tr("页", "pages")}</span></div>
    <h2 lang="en"><a href="{pdf}">{escape(title)}</a></h2>
    <p class="subtitle">{escape(subtitle)}</p>
    <p class="summary">{escape(summary)}</p>
    <div class="actions">
      <a class="pdf" href="{pdf}">{tr("阅读 PDF", "Read PDF")} ↗</a>
      <a href="{REPO}/tree/main/papers/{slug}">{tr("源码与复现", "Source &amp; replication")}</a>
      <a href="cite/{slug}.bib" download>BibTeX ↓</a>
    </div>
  </div>
</article>''')
    intro = tr('按初稿日期排列，点击标题阅读最新英文修订稿。', 'Ordered by first draft date. Select a title to read the latest revision.')
    return f'''<!doctype html>
<html lang="{lang}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{heading} · Yu Wang</title>
<meta name="description" content="{tr('Yu Wang 关于定投、回测与永续合约资金费率的工作论文及复现材料。', 'Research by Yu Wang on regular investing, backtests and perpetual funding rates. Papers, code and replication materials.')}">
<link rel="icon" href="mark.svg">
<link rel="stylesheet" href="style.css">
<script defer src="catalog.js"></script>
</head>
<body>
<header>
  <a class="brand" href="{tr('./','en.html')}"><img width="32" height="32" src="mark.svg" alt="">Yu Wang</a>
  <a href="{tr('en.html','./')}" lang="{tr('en','zh-CN')}">{tr("English","中文")}</a>
  <a href="{REPO}">GitHub ↗</a>
</header>
<div class="intro">
  <small>{tr("WORKING PAPERS", "RESEARCH ARCHIVE")}</small>
  <h1>{heading}</h1>
  <p>{intro}</p>
</div>
<nav hidden aria-label="{tr("筛选与排序","Filter and sort")}">
  {" ".join(filters)}
  <select aria-label="{tr("按初稿日期排序","Sort by first draft date")}">
    <option value="desc">{tr("最新在前","Newest first")}</option>
    <option value="asc">{tr("最早在前","Oldest first")}</option>
  </select>
</nav>
<main>
{chr(10).join(rows)}
</main>
<footer>
  <span>© Yu Wang</span>
  <a href="SHA256SUMS">{tr("校验 PDF","PDF checksums")}</a>
  <a href="{REPO}/archive/refs/heads/main.zip">{tr("下载全部论文与源码","Download papers and source")} ↓</a>
</footer>
</body>
</html>
'''


def build(args):
    entries = catalog()
    for directory in ('cite', 'previews'):
        (DOCS/directory).mkdir(exist_ok=True, parents=True)
    checksums = []
    for p in entries:
        slug = p['slug']
        pdf = DOCS / 'pdf' / (slug + '.pdf')
        if not args.site_only:
            compile_paper(slug, args.offline)
            subprocess.run(['pdftoppm', '-singlefile', '-scale-to', '480', '-png',
                            str(pdf), str(DOCS/'previews'/slug)], check=True)
        if not (DOCS/'previews'/f'{slug}.png').is_file():
            raise FileNotFoundError(slug)
        checksums.append(f'{hashlib.sha256(pdf.read_bytes()).hexdigest()}  pdf/{pdf.name}\n')
        bib = f'''@unpublished{{wang{p['date'][:4]}{slug.replace('-', '')},
  author = {{Wang, Yu}},
  title = {{{{{p['title']}}}}},
  year = {{{p['revision'][:4]}}},
  note = {{Working paper, revised {p['revision']}}},
  url = {{{SITE}pdf/{pdf.name}}}
}}
'''
        (DOCS/'cite'/f'{slug}.bib').write_text(bib, encoding='utf-8')
    (DOCS/'SHA256SUMS').write_text(''.join(checksums), encoding='utf-8')
    for filename in ('index.html', 'en.html'):
        (DOCS/filename).write_text(page(entries, filename == 'index.html'), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--offline', action='store_true', help='Only use cached TeX resources')
    parser.add_argument('--site-only', action='store_true', help='Reuse checked-in PDFs and previews')
    build(parser.parse_args())
