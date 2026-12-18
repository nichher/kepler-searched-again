import sys,re,urllib.request,urllib.parse
def ls(prefix,delim='/',maxk=1000,token=None):
    q={'list-type':'2','prefix':prefix,'max-keys':str(maxk)}
    if delim: q['delimiter']=delim
    if token: q['continuation-token']=token
    d=urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?'+urllib.parse.urlencode(q),timeout=60).read().decode()
    import xml.etree.ElementTree as ET
    root=ET.fromstring(d); ns={'s':root.tag.split('}')[0].strip('{')}
    pre=[e.findtext('s:Prefix',namespaces=ns) for e in root.findall('s:CommonPrefixes',ns)]
    keys=[(e.findtext('s:Key',namespaces=ns),e.findtext('s:Size',namespaces=ns)) for e in root.findall('s:Contents',ns)]
    nt=root.findtext('s:NextContinuationToken',namespaces=ns)
    return pre,keys,nt
if __name__=='__main__':
    p,k,t=ls(sys.argv[1], None if len(sys.argv)>2 else '/')
    for x in p: print('D',x)
    for x,s in k[:200]: print('F',s,x)
    print('more' if t else 'end')
