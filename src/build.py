"""Assemble the single-file page:  python3 build.py  ->  sanger_automator_standalone.html"""
from pathlib import Path

d = Path(__file__).resolve().parent
template = (d / 'template.html').read_text()
css = (d / 'app.css').read_text()
pairing, core, seqtools, ui, tools = [(d / n).read_text() for n in ('pairing.js', 'core.js', 'seqtools.js', 'ui.js', 'tools_ui.js')]
for name, code in (('pairing', pairing), ('core', core), ('seqtools', seqtools), ('ui', ui), ('tools', tools)):
    assert '</script' not in code.lower(), f'{name} contains a script end tag'
out = template.replace('/*CSS*/', css).replace('/*PAIRING*/', pairing).replace('/*CORE*/', core).replace('/*SEQTOOLS*/', seqtools).replace('/*UI*/', ui).replace('/*TOOLS*/', tools)
import base64
out = out.replace('/*LOGO*/', base64.b64encode((d / 'logo_small.png').read_bytes()).decode()).replace('/*FAVICON*/', base64.b64encode((d / 'favicon.png').read_bytes()).decode())
(d / 'sanger_automator_standalone.html').write_text(out)
if (d.parent / 'index.html').exists():          # inside the repository layout, also refresh the published copy
    (d.parent / 'app.html').write_text(out)
print('built', len(out), 'bytes')
