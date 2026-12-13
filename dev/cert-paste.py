# Lane cert: paste the generated blocks into dev/cert-findings-acc.md and
# append it to dev/cert-findings.md once.
#   uv run --no-project python dev/cert-paste.py   (from the worktree root)
import os
blocks = {
    'score': 'dev/cert-out/score-block.txt',
    'score-classes': 'dev/cert-out/score-classes.txt',
    'prec-base': 'dev/cert-out/prec-base-block.txt',
    'prec-lane': 'dev/cert-out/prec-lane-block.txt',
    'timing': 'dev/cert-out/timing-sum.log',
}
s = open('dev/cert-findings-acc.md', encoding='utf-8').read()
for k, f in blocks.items():
    body = open(f, encoding='utf-8', errors='replace').read().replace('\r', '').rstrip()
    s = s.replace('<!-- gen:%s -->' % k,
                  '<!-- gen:%s -->\n```\n%s\n```\n<!-- /gen:%s -->' % (k, body, k))
fd = open('dev/cert-findings.md', 'rb').read().decode('utf-8').replace('\r\n', '\n')
if '## Acceptance (generated' in fd:
    fd = fd[:fd.index('\n## Acceptance (generated')]
fd = fd.rstrip('\n') + '\n' + s
open('dev/cert-findings.md', 'wb').write(fd.replace('\n', '\r\n').encode('utf-8'))
print('pasted')
