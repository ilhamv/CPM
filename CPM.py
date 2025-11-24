import scipy.integrate
import time
import numpy as np
import math as ma
import matplotlib.pyplot as plt
import scipy as sp

tstart=time.clock() #Time at start

#==============================================================================
# Bickley-Neyler Function Kin(x)
#==============================================================================
def Kintg(th,n,x): #Integrand
    return ma.e**(-x/ma.cos(th))*ma.cos(th)**(n-1)
def Kin(n,x):
    return sp.integrate.quad(Kintg,0,ma.pi/2,args=(n,x))[0]

#==============================================================================
# Used Classes
#==============================================================================
class Region:
    def __init__(self,material,in_circles,out_circles):
        self.circi=in_circles
        self.circo=out_circles
        self.mat=material
    def __repr__(self):
        return repr((self.mat,self.circi,self.circo))
class Circle:
    def __init__(self,x,y,r):
        self.x=x
        self.y=y
        self.r=r        
    def __repr__(self):
        return repr((self.x,self.y,self.r))
class Trace:
    def __init__(self,T,x,y,R):
        self.T=T
        self.R=R
        self.x=x
        self.y=y
    def __repr__(self):
        return repr((self.T,self.x,self.y,self.R))

#==============================================================================
# Input
#==============================================================================
# Material properties
S   =[0     ,0      ,1.011698,1       ]
sigs=[0.3699,0.3445 ,0.323946,0.3202  ]
sigt=[0.7396,0.35075,0.324002,0.320256]
#sigt=[1.0405,0.35075,0.324002,0.320256]

# Primary Circle
r_space=[0.625,0.695,1.08,2.16,3.23,4.38,5.3125,5.65,5.74,6.,6.5,7.,8.,9.,10.,11.5,13.,15.23]
r_reg=[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]
r_mat=[0,1,2,2,2,2,2,2,1,3,3,3,3,3,3,3,3,3]

# Secondary Circles
rod_space=[[0.625,0.695]]
rod_reg=[[1,1]]
rod_mat=[[0,1]]
rod_ring=[[2.16,4.38]]
rod_num=[[5,10]]
rod_theta=[]
#rod_theta=[[[0.,72.,144.,216.,288.,360.],[0.,36.,72.,108.,144.,180.,216.,252.,288.,324.,360.]]]
if len(rod_num)!=0:
    for k in range(len(rod_space)):
        rod_theta.append([])
        for i in range(len(rod_ring[k])):
            rod_theta[k].append(list(np.arange(0,360,360/rod_num[k][i])))

# Numerical Parameters
Ny=17
Nalfa=4

print 'Nalfa=',Nalfa,', Ny=',Ny,', N=',Ny*Nalfa,'\n'

#==============================================================================
# Construct Primary Circles (x,y,r)
# and Defining Primary Region (mat.number, circle in, circle out)
#==============================================================================
for i in range(1,len(r_space)):r_space[-i]=r_space[-i]-r_space[-i-1]
circle=[Circle(0.,0.,0.)]
region=[0.]
for i in range(len(r_space)):
    d=r_space[i]/r_reg[i]
    for j in range(r_reg[i]):
        circle.append(Circle(0,0,circle[-1].r+d))
        region.append(Region(r_mat[i],[],[]))
region[1].circi=[1]
for i in range(2,len(circle)):
    region[i].circi.append(i)
    region[i].circo.append(i-1)
Npcircle=len(circle)

#==============================================================================
# Construct Secondary Circles / Rods (x,y,r)
# and Defining Secondary Region (mat.number, circle in, circle out)
#==============================================================================
rod_circle=[]
rod_m=[]
for k in range(len(rod_space)):
    for i in range(1,len(rod_space[k])):
        rod_space[k][-i]=rod_space[k][-i]-rod_space[k][-i-1]
    rod_circle.append([Circle(0.,0.,0.)])
    rod_m.append([0.])
    for i in range(len(rod_space[k])):
        d=rod_space[k][i]/rod_reg[k][i]
        for j in range(rod_reg[k][i]):
            rod_circle[k].append(Circle(0,0,rod_circle[k][-1].r+d))
            rod_m[k].append(rod_mat[k][i])

for k in range(len(rod_space)):
    for i in range(len(rod_ring[k])):
        r=rod_ring[k][i]
        for j in range(len(rod_theta[k][i])):
            x=(r**2/(1+(ma.tan(ma.radians(rod_theta[k][i][j])))**2))**0.5
            if 90<=rod_theta[k][i][j]<180:x=-x
            if 180<=rod_theta[k][i][j]<=270:x=-x
            y=x*ma.tan(ma.radians(rod_theta[k][i][j]))
            if rod_theta[k][i][j]==180:y=0.
            circle.append(Circle(x,y,rod_circle[k][1].r))
            region.append(Region(rod_m[k][1],[len(circle)-1],[]))
            for l in range(2,len(rod_circle[k])):
                circle.append(Circle(x,y,rod_circle[k][l].r))
                region.append(Region(rod_m[k][l],[len(circle)-1],[len(circle)-2]))

fig,geom=plt.subplots()
plt.axes()
for i in range(1,len(circle)):
    x=circle[i].x
    y=circle[i].y
    r=circle[i].r
    c=plt.Circle((x,y),r,fill=False)
    plt.text(x,y+r,str(i))
    plt.gca().add_patch(c)
    plt.axis('scaled')

#==============================================================================
# Intersect Regions
#==============================================================================
istart=1
for j in range(Npcircle,len(circle)):
    M=(circle[j].x**2+circle[j].y**2)**0.5
    i=istart
    while i<Npcircle:
        if M>=circle[i].r+circle[j].r:istart=i
        elif M<=circle[i].r-circle[j].r:
            if M<=circle[i-1].r-circle[j].r:
                break
            if circle[region[i].circo[-1]].x==circle[j].x and circle[region[i].circo[-1]].y==circle[j].y:
                region[i].circo.pop(-1)
            region[i].circo.append(j)
        else:            
            region.insert(j+k,Region(int(region[j+k].mat),list(region[j+k].circi),list(region[j+k].circo)))
            region[j+k].circi.append(i)
            region[j+k+1].circo.append(i)
            k=k+1
            if circle[region[i].circo[-1]].x==circle[j].x and circle[region[i].circo[-1]].y==circle[j].y:
                region[i].circo.pop(-1)
            region[i].circo.append(j)
        i=i+1

mi, se = divmod(time.clock()-tstart, 60)
ho, mi = divmod(mi, 60)
print 'Region geometry done, time elapsed: %02d:%02d:%02d' % (ho, mi, se)

#==============================================================================
# Calculate Region Analytical Volume
#==============================================================================
def VI(xs,ys,rs,rp):
    M=(xs**2+ys**2)**0.5
    if rp-rs<M<rs+rp:
        q=rp**2-rs**2+xs**2+ys**2
        a=ys**2+xs**2
        b=-q*xs
        c=q**2/4-rp**2*ys**2
        D=b**2-4*a*c
        if ys==0:
            x1=-b/2/a
            x2=x1
            y1=(rp**2-x1**2)**0.5
            y2=-(rp**2-x1**2)**0.5
        else:
            x1=(-b+D**0.5)/2/a
            x2=(-b-D**0.5)/2/a
            y1=(q-2*xs*x1)/2/ys
            y2=(q-2*xs*x2)/2/ys
        d=((x1-x2)**2+(y1-y2)**2)**0.5
        thetap=1-d**2/2/rp**2
        thetap=ma.degrees(ma.acos(thetap))
        thetas=1-d**2/2/rs**2
        thetas=ma.degrees(ma.acos(thetas))
        Lp=thetap/360*ma.pi*rp**2
        Ls=thetas/360*ma.pi*rs**2
        Lp=Lp-0.5*rp**2*ma.sin(ma.radians(thetap))
        Ls=Ls-0.5*rs**2*ma.sin(ma.radians(thetas))
        return Lp+Ls
    else:return 0.
Va=np.zeros(len(region))

for i in range(1,Npcircle):
    inp=region[i].circi[0]
    Va[i]=Va[i]+ma.pi*circle[inp].r**2
    if inp>1:
        outp=inp-1
        Va[i]=Va[i]-ma.pi*circle[outp].r**2
    for j in range(1,len(region[i].circo)):
        outs=region[i].circo[-j]
        vi=VI(circle[outs].x,circle[outs].y,circle[outs].r,circle[inp].r)
        Va[i]=Va[i]-vi
        if vi==0:
            Va[i]=Va[i]-ma.pi*circle[outs].r**2
        if inp>1:
            Va[i]=Va[i]+VI(circle[outs].x,circle[outs].y,circle[outs].r,circle[outp].r)

for i in range(Npcircle,len(region)):
    ins=region[i].circi[0]

    if len(region[i].circi)==2:        
        inp=region[i].circi[1]
        Va[i]=Va[i]+VI(circle[ins].x,circle[ins].y,circle[ins].r,circle[inp].r)
        if len(region[i].circo)!=0:
            if region[i].circo[0]>=Npcircle:
                outs=region[i].circo[0]
                vi=VI(circle[outs].x,circle[outs].y,circle[outs].r,circle[inp].r)
                Va[i]=Va[i]-vi
                if vi==0:
                    Va[i]=Va[i]-ma.pi*circle[outs].r**2

    else:
        Va[i]=Va[i]+circle[ins].r**2*ma.pi
        if len(region[i].circo)==2:
            outs=region[i].circo[0]
            Va[i]=Va[i]-circle[outs].r**2*ma.pi

    if len(region[i].circo)!=0:
        if region[i].circo[-1]<Npcircle:
            outp=region[i].circo[-1]
            Va[i]=Va[i]-VI(circle[ins].x,circle[ins].y,circle[ins].r,circle[outp].r)

    if len(region[i].circo)==2:
        outp=region[i].circo[1]
        outs=region[i].circo[0]
        Va[i]=Va[i]+VI(circle[outs].x,circle[outs].y,circle[outs].r,circle[outp].r)

#==============================================================================
# Calculate Trace Table Entries
#==============================================================================
alfa=np.arange(0.,180.,180./Nalfa)
Rref=circle[Npcircle-1].r
y=np.arange(Rref/Ny,2*Rref,2*Rref/Ny)
trace=[]
for ai in range(Nalfa):
    trace.append([])
    if alfa[ai]==90:Cref=-Rref
    else:
        M=ma.tan(ma.radians(alfa[ai]))
        Cref=-Rref*(1+M**2)**0.5
    for yi in range(Ny):
        trace[ai].append([])
        rho=abs(y[yi]-Rref)
        if alfa[ai]==90:
            C=Cref+y[yi]
            l=plt.Line2D((C,C),(-(Rref**2-C**2)**0.5,(Rref**2-C**2)**0.5),alpha=0.3,color='r')                    
        else:
            C=(Rref-y[yi])*Cref/Rref
            a=1+M**2
            b=2*M*C
            c=C**2-Rref**2
            x1=(-b+(b**2-4*a*c)**0.5)/2/a
            x2=(-b-(b**2-4*a*c)**0.5)/2/a
            y1=M*x1+C
            y2=M*x2+C
            l=plt.Line2D((x1,x2),(y1,y2),alpha=0.3,color='r')
        plt.gca().add_line(l)

        ix=[Npcircle-1]+list(np.arange(1,Npcircle-1))+list(np.arange(Npcircle,len(circle)))
        for i in ix:
            if alfa[ai]==90:
                a=1.
                b=-2*circle[i].y
                c=((C-circle[i].x)**2-circle[i].r**2+circle[i].y**2)
            else:
                a=1+M**2
                b=2*(M*(C-circle[i].y)-circle[i].x)
                c=(circle[i].x**2+(C-circle[i].y)**2-circle[i].r**2)
            D=b**2-4*a*c                    
            if D>0:
                if alfa[ai]==90:
                    x1=C
                    x2=C
                    y1=(-b-(D)**0.5)/2/a
                    y2=(-b+(D)**0.5)/2/a
                else:
                    x1=(-b-(D)**0.5)/2/a
                    x2=(-b+(D)**0.5)/2/a
                    y1=M*x1+C
                    y2=M*x2+C
                if i==Npcircle-1:xref,yref=x1,y1
                c=plt.Circle((x1,y1),0.005,color='b')
                plt.gca().add_patch(c)
                c=plt.Circle((x2,y2),0.005,color='b')
                plt.gca().add_patch(c)
                Tnew1=((x1-xref)**2+(y1-yref)**2)**0.5
                Tnew2=((x2-xref)**2+(y2-yref)**2)**0.5
                trace[ai][yi].append(Trace(Tnew1,x1,y1,0))
                trace[ai][yi].append(Trace(Tnew2,x2,y2,0))
            trace[ai][yi].sort(key=lambda x:x.T)
        for i in range(1,len(trace[ai][yi])):
            trace[ai][yi][-i].T=trace[ai][yi][-i].T-trace[ai][yi][-i-1].T
            trace[ai][yi][-i].x=(trace[ai][yi][-i].x+trace[ai][yi][-i-1].x)/2
            trace[ai][yi][-i].y=(trace[ai][yi][-i].y+trace[ai][yi][-i-1].y)/2
            for j in range(1,len(region)):
                logic=True
                for k in range(len(region[j].circi)):
                    ci=region[j].circi[k]
                    if (trace[ai][yi][-i].x-circle[ci].x)**2+(trace[ai][yi][-i].y-circle[ci].y)**2>=circle[ci].r**2:
                        logic=False
                        break
                if logic==True:
                    for k in range(len(region[j].circo)):
                        ci=region[j].circo[k]
                        if (trace[ai][yi][-i].x-circle[ci].x)**2+(trace[ai][yi][-i].y-circle[ci].y)**2<circle[ci].r**2:
                            logic=False
                            break
                if logic==True:
                    trace[ai][yi][-i].R=j
        trace[ai][yi].pop(0)

mi, se = divmod(time.clock()-tstart, 60)
ho, mi = divmod(mi, 60)
print 'Trace table done, time elapsed: %02d:%02d:%02d' % (ho, mi, se)

#==============================================================================
# Calculating Collision Probability Matrix Entries
# and Region Numerical Volume
#==============================================================================
V=np.zeros(len(region))
pcol=np.zeros((len(region),len(region)))
Walfa=1./Nalfa/2
Wy=2*Rref/Ny
W=Walfa*Wy

for ai in range(Nalfa):
    for yi in range(Ny):
        for tj in range(len(trace[ai][yi])):
            j=trace[ai][yi][tj].R
            Tj=trace[ai][yi][tj].T*sigt[region[j].mat]
            pcol[j][j]=pcol[j][j]+W*2*(Tj-(Kin(3,0)-Kin(3,Tj)))
            V[j]=V[j]+W*2*trace[ai][yi][tj].T
            Tij=0
            for ti in range(tj+1,len(trace[ai][yi])):
                i=trace[ai][yi][ti].R
                Ti=trace[ai][yi][ti].T*sigt[region[i].mat]
                pcol[i][j]=pcol[i][j]+W*(Kin(3,Tij)-Kin(3,Tij+Tj)-Kin(3,Tij+Ti)+Kin(3,Tij+Tj+Ti))
                pcol[j][i]=pcol[j][i]+W*(Kin(3,Tij)-Kin(3,Tij+Tj)-Kin(3,Tij+Ti)+Kin(3,Tij+Tj+Ti))
                Tij=Tij+Ti


unint=[]
for i in range(1,len(region)):
    for j in range(1,len(region)):
        if pcol[i][j]/V[j]/sigt[region[j].mat]>1.: print 'weird',i,j,pcol[i][j]/V[j]/sigt[region[j].mat]
        if pcol[i][j]/V[j]/sigt[region[j].mat]==0:unint.append((i,j))    
R=np.zeros(len(region))
for j in range(1,len(region)):
    tot=0
    for i in range(1,len(region)):
        tot=tot+pcol[i][j]
    R[j]=V[j]*sigt[region[j].mat]-tot
    
for i in range(1,len(region)):
    pcol[i][i]=pcol[i][i]+R[i]*R[i]/sum(R)
    for j in range(i+1,len(region)):
        pcol[i][j]=pcol[i][j]+R[j]*R[i]/sum(R)
        pcol[j][i]=pcol[i][j]
    
mi, se = divmod(time.clock()-tstart, 60)
ho, mi = divmod(mi, 60)
print 'Coll. prob. matrix done, time elapsed: %02d:%02d:%02d' % (ho, mi, se)
    
#==============================================================================
# Calculate Flux
#==============================================================================
A=np.zeros((len(region)-1,len(region)-1))
B=np.zeros(len(region)-1)
    
for i in range(1,len(region)):
    for j in range(1,len(region)):
        B[i-1]=B[i-1]+S[region[j].mat]*pcol[i][j]/sigt[region[j].mat]
        if i==j:A[i-1][j-1]=V[i]*sigt[region[i].mat]-sigs[region[i].mat]*pcol[i][i]/sigt[region[i].mat]
        else:A[i-1][j-1]=-sigs[region[j].mat]*pcol[i][j]/sigt[region[j].mat]
    
flux=np.linalg.solve(A,B)
mi, se = divmod(time.clock()-tstart, 60)
ho, mi = divmod(mi, 60)
print 'Flux done, time elapsed: %02d:%02d:%02d' % (ho, mi, se)
Vcek=[]
for i in range(1,len(V)):
    Vcek.append(abs(V[i]-Va[i])/Va[i]*100)
print '\nNotes:'
if len(unint)!=0:
    print '*Uninteracted pairs (while black) -->',len(unint)/2
print '*Worst numerical volume -->',max(Vcek),'% (region',Vcek.index(max(Vcek))+1,')'
#==============================================================================
# Plot
#==============================================================================
Y=[flux[0],flux[1],flux[2],flux[3],flux[20],flux[18],flux[19],flux[21],flux[4],flux[5],flux[40],flux[38],flux[39],flux[41],flux[6],flux[7],flux[8],flux[9],flux[10],flux[11],flux[12],flux[13],flux[14],flux[15],flux[16],flux[17]]
X=[0,0.625,0.695,1.08,2.16-0.695,2.16-0.625,2.16,2.16+0.625,2.16+0.695,3.23,4.38-0.695,4.38-0.625,4.38,4.38+0.625,4.38+0.695,5.3125,5.65,5.74,6.,6.5,7.,8.,9.,10.,11.5,13.]
Z=[0.625,0.695,1.08,2.16-0.695,2.16-0.625,2.16,2.16+0.625,2.16+0.695,3.23,4.38-0.695,4.38-0.625,4.38,4.38+0.625,4.38+0.695,5.3125,5.65,5.74,6.,6.5,7.,8.,9.,10.,11.5,13.,15.23]
Z=list(np.array(Z)-np.array(X))
plt.title('Geometry and Ray Trace')
fig,plot=plt.subplots()
plot.bar(X,Y,Z,color=['0.75','0.','1.','1.','0.','0.75','0.75','0.','1.','1.','0.','0.75','0.75','0.','1.','1.','0.','1.','1.','1.','1.','1.','1.','1.','1.','1.'])
plot.set_xlabel('Radius (cm)')
plot.set_ylabel('Flux')
plot.set_title(r'Flux Distribution along Line A ($N_\alpha$='+str(Nalfa)+r';$N_y$='+str(Ny)+r';$N$='+str(Nalfa*Ny)+')')
fig,plotV=plt.subplots()
X=np.arange(0.5,78)
clor=[]
for i in range(1,len(region)):
    if region[i].mat==0:
        clor.append('0.75')
    elif region[i].mat==1:
        clor.append('0')
    else: clor.append('1')
plt.bar(X,Vcek,width=1,color=clor)
plt.xticks(np.arange(1,len(Vcek)+1))
plotV.set_title('Numerical-Analytical Volume Relative Difference')
plotV.set_ylabel('Relative Difference (%)')
plotV.set_xlabel('Region Number')