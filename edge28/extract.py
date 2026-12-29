from pathlib import Path
src=Path('spec.md').read_text(encoding='utf-8-sig').split('```python\n')[1].split('```')[0]
Path('submitted.py').write_text(src,encoding='utf-8')

