import glob, os
print('answers')
for p in glob.glob('/sys/class/power_supply/*'):
    g = lambda n: open(p + '/' + n).read().strip() if os.path.exists(p + '/' + n) else '-'
    print(os.path.basename(p), g('type'), 'online', g('online'), 'status', g('status'), 'capacity', g('capacity'))
print('load', os.getloadavg(), 'threads', os.cpu_count())
