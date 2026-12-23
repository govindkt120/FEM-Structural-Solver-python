"""1D tapered axial bar FEM solver built from scratch in Python under distributed and point loads, with reaction force equilibrium check and analytical validation."""



import numpy as np
import matplotlib.pyplot as mp



len=1000 #Length of bar(mm)
n_element=10 # Number of element
node=n_element+1 #Number of Node
n=node
x=0
le=len/n_element #Length of each Element
l=np.linspace(0,(n-1)*le,n)
E=200e3 #Young's Modulus(MPa)
area1=500 #Area at Fixed End(mm^2)
area2=200 #Area at Free End
area=np.zeros(n)
area[0]=area1
area[n-1]=area2
p=5000 #point load at free end
for i in range(1,n-1):
        x=x+le
        area[i]=area1-(area1-area2)*x/len   

    #Local Stifness Matrix
k=np.zeros((2,2,n-1))
for i in range(0,n-1):
        k[:,:,i]=((area[i+1]+area[i])*E/(2*le))*np.array([[1,-1],[-1,1]])
    # Global Stifness matrix
K=np.zeros((n,n))
for i in range(n-1):
        y=np.array([i,i+1])
        K[np.ix_(y,y)]+=k[:,:,i]
q=10 #Distributed load intensity(N/mm)
    #Local Force Vector
f=np.zeros((2,n-1))
for i in range(n-1):
        f[:,i]=(q*le/2)*np.array([1,1])
    
    #Global force Matrix
F=np.zeros((n,1))
for i in range(n-1):
        y=np.array([i,i+1])
        F[y,0] +=f[:,i]

F[n-1] +=5000 #Point load at free end(N)
        #Displacement Matrix
u=np.zeros(n)
u[0]=0 #Boundry Condition
u[1:]=np.linalg.solve(K[1:,1:],F[1:,0])
# Stress & Strain Calculation
s=np.zeros((n-1,1)) #stress matrix
e=np.zeros((n-1,1)) #strain Matrix
for i in range(0,n-1):
        e[i]=(u[i+1]-u[i])/le
        s[i]=(E*e[i])
    #Data Ploting
mp.figure(figsize=(12,10))
mp.subplot(3,1,1)
mp.title("Displacement Vs Position")
mp.plot(l,u)
mp.xlabel("Position(mm)")
mp.ylabel("Displacement(mm)")
mp.grid()
        
    
mp.subplot(3,1,2)
mp.title("Strss vs Position")
for i in range(0,n-1):
        mp.plot([l[i],l[i+1]],[s[i],s[i]])
mp.xlabel("Position(mm)")
mp.ylabel("Strss(MPa)")
mp.grid()
        
    
mp.subplot(3,1,3)
mp.title("Stress Vs Strain")
mp.plot(e,s)
mp.xlabel("Strain")
mp.ylabel("Stress(MPa)")
mp.grid()

mp.tight_layout(pad=3.0)



#Reaction Force
r=-np.dot(K[0,:],u)+F[0,0]
print(f"Reaction force at fixed end:{r:.2f}N")

#Analytical solution
x=np.linspace(0,len,n)
areae=area1-(area1-area2)*x/len
# se=np.zeros((1,n-1))

#Stress
c=(area1-area2)/len
s_exact=(p+q*(len-x))/areae #Analytical Stresses
e_exact=s_exact/E #Analytical strain
u_exact=(q*x+(p+q*len-(q*area1)/c)*np.log(area1/(area1-c*x)))/(E*c)

mp.subplot(3,1,2)
mp.plot(x,s_exact,"--k",label="Analytical stress")
mp.legend()
mp.subplot(3,1,3)
mp.plot(e_exact,s_exact,"--k",label="Analytical stress and strain")
mp.legend()

mp.subplot(3,1,1)

mp.plot(x,u_exact,"--k",label="Analytical node displacment")
mp.legend()
mp.show()

# Error calculation
tip_error = abs(u[-1] - u_exact[-1]) / abs(u_exact[-1]) * 100
max_abs_error = np.max(np.abs(u - u_exact))

print(f"Tip FEM displacement:        {u[-1]:.6f} mm")
print(f"Tip Analytical displacement: {u_exact[-1]:.6f} mm")
print(f"Tip displacement error:      {tip_error:.4f}%")
print(f"Max nodal absolute error:    {max_abs_error:.6f} mm")



        

