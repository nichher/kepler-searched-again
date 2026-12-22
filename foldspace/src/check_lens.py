import sys; sys.path.insert(0,'/home/claude/foldspace/src')
import numpy as np, lens
from lens import *
y=np.linspace(.01,30,300001); A=Apt('E',y); i=A.argmin(); print('Ellis min',A[i],'at',y[i],' crosses 1 at',y[np.argmax(A<1)])
def comp(b):
    th=max(1+b/3,b);s=1/(1+b)**.5
    for _ in range(100): th-=(th**3-b*th**2-1)/(3*th**2-2*b*th); s-=(s**3+b*s*s-1)/(3*s*s+2*b*s)
    a1=th/(b*(1+2/th**3));a2=s/(b*(1+2/s**3)); return a2/(a1+a2),-s
print('A2/A, theta2 at b=2,3',comp(2.),comp(3.),'Abe text: 0.034 -0.618; 0.013 -0.532')
pc=3.0856776e13
for a in (1,100,1e4): 
    x=[]
    for DS,DL in((8e3,4e3),(5e4,2.5e4)): x.append((np.pi/4*DL*(DS-DL)/DS*pc*a*a)**(1/3))
    print('RE',a,'km: %.3g %.3g'%tuple(x))
from scipy.integrate import quad
print('tau coefficient',(5*0+1)*np.pi*(np.pi/4)**(2/3)*quad(lambda x:(x*(1-x))**(2/3),0,1)[0],'(Abe .785)  rate',2*(np.pi/4)**(1/3)*quad(lambda x:(x*(1-x))**(1/3),0,1)[0],'(Abe .978)')
# ray shooting check (independent): shoot image-plane grid, uniform-in-image, weight by I(source)
def shoot(k,u,rho,n=4000):
    L=u+rho+3.0; g=(np.arange(n)+.5)/n*2*L-L; X,Y=np.meshgrid(g,g); r=np.hypot(X,Y)
    d={'E':1/r**2,'P':1/r,'N':-1/r}[k]  # inward pull magnitude; beta vec = th - d*unit
    bx=X-d*X/r-u; by=Y-d*Y/r; q=(bx*bx+by*by)/rho**2; m=q<1
    return I(q[m]).sum()*(2*L/n)**2/(FN*rho**2)
for k in 'EPN':
    for u,rho in((0,.5),(.7,.5),(1.4,.5),(2.2,.5),(0,2),(2,2),(3.2,2),(0,5),(4.7,5)):
        a=Afs(k,u,rho); b=shoot(k,u,rho); print(k,u,rho,'%.5f %.5f %.1e'%(a,b,a-b))
