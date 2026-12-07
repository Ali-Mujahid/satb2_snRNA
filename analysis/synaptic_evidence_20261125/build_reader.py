"""Build identical self-contained offline and public Pages applications."""
import json
import re
from pair_sets import compare_pairs
from binding_audit import annotate_pairs
import zipfile
from pathlib import Path

root = Path(__file__).resolve().parent
site = root.parents[1] / 'site'
source = root / 'reader'
release = 'atlas-v3.16.2-single-plot-loading-20261207'

def inline_script(path):
    code = path.read_text().replace('</script', r'<\/script')
    return '<script>\n' + code + '\n</script>'

page = (source / 'index.html').read_text()
page = re.sub(r'<!-- READER_ENTRY_START -->.*?<!-- READER_ENTRY_END -->', '', page, flags=re.S)
page = page.replace('<link rel="stylesheet" href="evidence.css">', '<style>' + (source / 'evidence.css').read_text() + '</style>')
pdf_script = inline_script(site / 'vendor/jspdf.umd.min.js')
page = page.replace('<script src="../vendor/jspdf.umd.min.js"></script>', pdf_script)
payload = json.loads((root / 'results/data.json').read_text())
payload['pairs'], payload['bindingAudit'] = annotate_pairs(payload['pairs'], root / 'results')
payload['pairRoles'] = compare_pairs(payload, root / 'results')
data = json.dumps(payload, separators=(',', ':'), allow_nan=False).replace('<', r'\u003c')
page = page.replace('<script src="pair_views.js"></script>', inline_script(source / 'pair_views.js'))
page = page.replace('<script src="binding_views.js"></script>', inline_script(source / 'binding_views.js'))
page = page.replace('<script src="binding_heatmap.js"></script>', inline_script(source / 'binding_heatmap.js'))
page = page.replace('<script src="binding_poster.js"></script>', inline_script(source / 'binding_poster.js'))
page = page.replace('<script src="pair_example_views.js"></script>', inline_script(source / 'pair_example_views.js'))
page = page.replace('<script src="evidence.js"></script>', '<script type="application/json" id="sourceData">' + data + '</script>' + inline_script(source / 'evidence.js'))
page = page.replace('ATLAS_RELEASE_TAG', release)
page = '\n'.join(line.rstrip() for line in page.splitlines()) + '\n'
(root / 'offline.html').write_text(page)
with zipfile.ZipFile(root / 'synaptic_evidence.zip', 'w', compression=zipfile.ZIP_DEFLATED) as archive:
    for file in [root / 'offline.html', *sorted((root / 'results').iterdir())]:
        archive.write(file, file.relative_to(root))
# Data, plot code and stylesheet travel with the public page. Its optional PDF
# export helper reuses the already-published same-origin vendor file; it is
# deferred so charts render without waiting on this helper. The offline copy
# retains the helper inline. No raw-GitHub fetch/bootstrap is used for charts.
normalized_pdf = '\n'.join(line.rstrip() for line in pdf_script.splitlines())
public_page = page.replace(normalized_pdf, '<script defer src="../vendor/jspdf.umd.min.js"></script>', 1)
(site / 'synaptic_evidence/index.html').write_text(public_page)
