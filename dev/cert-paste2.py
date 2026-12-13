# second set of generated blocks (dev/cert-paste.py first)
more = ("    'driver2': 'dev/cert-out/driver2-block.txt',\n"
        "    'weak-lane': 'dev/cert-out/weak-lane-block.txt',\n"
        "    'weak-base': 'dev/cert-out/weak-base-block.txt',\n"
        "    'stop-base': 'dev/cert-out/stop-base-block.txt',\n")
exec(open('dev/cert-paste.py').read().replace("blocks = {\n", "blocks = {\n" + more))
