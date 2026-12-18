import sys,re,urllib.request,urllib.parse
def ls(prefix,delim='/',maxk=1000,token=None):
    q={'list-type':'2','prefix':prefix,'max-keys':str(maxk)}
    if delim: q['delimiter']=delim
    if token: q['continuation-token']=token
    d=urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?'+urllib.parse.urlencode(q),timeout=60).read().decode()
    pre=re.findall(r'<Prefix>([^<]+)</Prefix>',d)[1:] if delim else []
    keys=re.findall(r'<Key>([^<]+)</Key><LastModified>[^<]+</LastModified><ETag>[^<]+</ETag><ChecksumAlgorithm>[^<]*</ChecksumAlgorithm>(?:<ChecksumType>[^<]*</ChecksumType>)?<Size>(\d+)</Size>',d)
    if not keys: keys=re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>',d)
    nt=re.findall(r'<NextContinuationToken>([^<]+)</NextContinuationToken>',d)
    return pre,keys,(nt[0] if nt else None)
if __name__=='__main__':
    p,k,t=ls(sys.argv[1], None if len(sys.argv)>2 else '/')
    for x in p: print('D',x)
    for x,s in k[:200]: print('F',s,x)
    print('more' if t else 'end')
