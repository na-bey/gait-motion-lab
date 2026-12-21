"""Build a portable, self-contained inspector. No server or network required."""
from base64 import b64encode
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def build_viewer(out):
    out = Path(out)
    assets = ROOT / 'view'
    data = json.loads((out / 'data.json').read_text(encoding='utf-8'))
    if not data.get('clips'):
        raise ValueError('No clips')
    for clip in data['clips']:
        if not re.fullmatch(r'[A-Za-z0-9_]+', clip['id']) or not clip['frames']:
            raise ValueError('Invalid clip or empty timeline')
    inline = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    inline = inline.replace('&', r'\u0026').replace('<', r'\u003c').replace('>', r'\u003e')
    # File origins are opaque in several browsers. Embed the exact export bytes
    # so saving either format never needs a request to a sibling file.
    outputs = {}
    for clip in data['clips']:
        for ext in ('csv', 'bvh'):
            filename = clip['id']+'.'+ext
            asset = out / filename
            if asset.is_symlink():
                raise ValueError('Linked files are not supported')
            outputs[filename] = b64encode(asset.read_bytes()).decode('ascii')

    def source(name):
        return (assets / name).read_text(encoding='utf-8')
    page = (source('index.html')
            .replace('/*STYLE*/', source('lab.css'))
            .replace('/*RENDER*/', source('render.js'))
            .replace('/*CONTROLS*/', source('lab.js'))
            .replace('/*EXPORTS*/', json.dumps(outputs, separators=(',', ':')))
            .replace('/*CLIPS*/', inline))
    target = out / 'index.html'
    with target.open('x', encoding='utf-8', newline='\n') as f:
        f.write(page)
    return target
