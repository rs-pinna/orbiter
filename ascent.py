#!/usr/bin/python
# -*- coding: utf-8 -*-
# PROGRAMMA DI ANALISI ASCENT - ROBERTO S. PINNA 2015 - 2022

#%% library
import string   #
import sys
import os
import subprocess
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import odeint, solve_ivp
import plotly.express as px
import plotly.io as pio
pio.renderers.default='browser'

import module.utils as ut
import module.aircraft as ac

CONST = ut.CONST()
ACS = ac.specs()

#%% init

####### SIMULATION PARAMETER

tmax=100    # simulation time s
hz=20.0        # sampling rate

###### INITIALIZE

vx=0.0        # horiz speed m/s
vy=0.0        # vert speed m/s
v=0.0        # speed magnitude m/s
t=0.0        # indipendnt variable, time, s
y=0.0        # zero alt m
mark1=0
t1=0.0
x1=0.0
y1=0.0
vx1=0.0
vy1=0.0
ax1=0.0
ay1=0.0

df = pd.DataFrame({'x' : [1,2,3], 'y': [1,2,4]})

#fig = px.scatter(df, x='x', y='y')
#fig.show()

"""
output_t_y = file("output_t_y.dat", 'w')        #imposta file del nuovo file
output_t_dnp = file("output_t_dnp.dat", 'w')        #imposta file del nuovo file
output_t_vo = file("output_t_vo.dat", 'w')        #imposta file del nuovo file
"""
#%% Test ode
a = {'Time': np.arange(0,10001)/100}
df = pd.DataFrame(data=a)

x0=1
vx0=10
y0=1
vy0=12000
M = 100
k = 0.0
g = -9.8
ax0=0 -k*vx0**2
ay0= g - k*vy0**2
vect=[x0,vx0,ax0,y0,vy0,ay0,M]

def ode_xy(t, y0, dt, k, g):
    #print( t, y0, k, g )
    x, vx, ax , y, vy, ay, M = y0
    k4 , k5,k6 = [1]*3
    print(t)
    if y <= 0:
        ay = -vy/dt
        vy = 0
    dxdt = lambda vx: vx
    dvxdt = lambda: ax
    daxdt = lambda: -np.sign(vx)*(k*2*vx*ax)
    dydt = lambda vy: vy
    dvydt = lambda vy: ay
    daydt = lambda vy,ay: - np.sign(vy)*(k*2*vy*(ay)) + CONST.Gg*CONST.Mt*(2/(y+CONST.Rt)**3)*vy
    dMdt = lambda: -0.1
    
    dFdt = [dxdt(vx), dvxdt(), daxdt(), dydt(vy)*k4, dvydt(vy)*k5, daydt(vy,ay)*k6, dMdt()]     # dx/dt, dv/dt, da/dt derivati rispetto al tempo
    return dFdt  #, dvdt

def ode_rocket(t, y0, dt, k, g):
    #print( t, y0, k, g )
    Fx = 0
    Fy = 0
    x, vx, ax , y, vy, ay, M = y0
    k4 , k5,k6 = [1]*3
    print(t)
    if y <= 0:
        ay = -vy/dt
        vy = 0
        ax = -vx/dt
        vy = 0
    dMdt = -0.1
    dxdt = lambda vx: vx
    dvxdt = lambda: ax
    daxdt = lambda: Fx*(-dMdt/M**2) -np.sign(vx)*(k*2*vx*ax)
    dydt = lambda vy: vy
    dvydt = lambda vy: ay 
    daydt = lambda vy,ay: Fy*(-dMdt/M**2) - np.sign(vy)*(k*2*vy*(ay)) + CONST.Gg*CONST.Mt*(2/(y+CONST.Rt)**3)*vy
    
    
    dFdt = [dxdt(vx), dvxdt(), daxdt(), dydt(vy)*k4, dvydt(vy)*k5, daydt(vy,ay)*k6, dMdt]     # dx/dt, dv/dt, da/dt derivati rispetto al tempo
    return dFdt  #, dvdt

def myinteg(time):
    g = -9.8
    k = 0.01
    x0, x_ = [1000, 1000]
    v0, v_=[-0.1, -0.1]
    a_ = g
    t=0
    Fx = lambda t, v_: v_*t
    Fv = lambda t, a_: a_*t
    Facc = lambda v_: g + k*(v_**2)
    result = np.array([[0,0,0]])
    t_ = 0
    for index, t in enumerate(time):
        dt = t-t_
        calc = np.array( [ [ x_ + Fx(dt,v_), v_ + Fv(dt,a_), Facc(v_) ] ] )
        result = np.append(result, calc, axis=0)
        x_ = calc[0,0]
        v_ = calc[0,1]
        a_ = calc[0,2]
        t_ = t
            
    return result[1:]

dt=1/10
res2 = solve_ivp(fun=ode_rocket, t_span=(0,1000), y0=vect, method='DOP853', args=(dt, k, g), max_step=dt)
#res2 = myinteg(df['Time'])

#df2 = pd.DataFrame(data=res, columns=('x','vx','ax','y','vy','ay','Mass'))
#df = pd.concat([df,df2], axis=1)

df3= pd.DataFrame(data=( res2.y.T), columns=('x','vx','ax','y','vy','ay','Mass'))

#plt.plot(df['x'], df['y'], 'k', label='pos(t)')
#plt.plot(df['x'], df['vy'], 'g', label='vel(t)')
#plt.plot(df['x'], df['ay'], 'r', label='acc(t)')
plt.plot(df3['x'], df3['y'], 'c', label='mypos(t)')
plt.plot(df3['x'], df3['vy'], 'y', label='myvely(t)')
plt.plot(df3['x'], df3['ay'], 'b', label='myaccy(t)')
plt.plot(df3['x'], df3['vx'], 'g', label='myvelx(t)')
plt.plot(df3['x'], df3['ax'], 'r', label='myaccx(t)')



plt.legend(loc='best')
plt.xlabel('t')
plt.grid()
plt.show()

#quit
#%% MAIN

for i in range(0,tmax*int(hz)+1):
    t = i/hz    
    if t >= ACS.tf1:
        F1=0.0
        A1=0.0
        M1=0.0
        M1tank=0.0
    if t >= ACS.tf2:
        F2=0.0
        A2=0.0
        M2=0.0
        M2tank=0.0
        
    pitch, mark = pitch_func(y1,mark1)
    M = mass_func(t)
    ax = Hacc_func(y1,vx1,vy1,M,pitch)
    ay = Vacc_func(y1,vx1,vy1,M,pitch)
    vx = vx_func(vx1,ax,t1)
    vy = vy_func(vy1,ay,t1)
    x = x_func(x1,vx,ax,t1)
    y = y_func(y1,vy,ay,t1)
    Fax = Fa_func(y,vx)
    Fay = Fa_func(y,vy)
    ro = ro_func(y)
    vo = vx + vo0

    # UPdate variab    
    t1=t
    x1=x
    y1=y
    vx1=vx
    vy1=vy
    ax1=ax
    ay1=ay
    mark1 = mark
    print( mark )
    FMR=((F1+F2)-(Fax**2+Fay**2)**0.5)/(M*CONST.g)        #rapporto spinta netta peso
    dnp=((Fax**2+Fay**2)**0.5)/(ACS.A0+ACS.A1+ACS.A2)    # total dynamic pressure Pa
    #print( "t " +str(t) + " x " + str(x) + " y " + str(y) + " vo " + str(vo) + " vy " + str(vy) + " ax "+str(ax) + " ay " + str(ay) + " p " + str(pitch*180/3.1416) + " M " + str(M) + " ro " + str(ro))
    if y < -1:
        print("CRASH")
        break

    output_t_y.write(str(t) + "    " + str(y) + '\n')
    output_t_dnp.write(str(y) + "    " + str(vx/(vy+1)) + '\n')
    #output_t_vo.write(str(t) + "    " + str(pitch/3.1416*180) + '\n')
    output_t_vo.write(str(t) + "    " + str(vy) + '\n')    

    
#%% Output    
output_t_y.close()
output_t_dnp.close()
output_t_vo.close()
os.system('touch plot.tmp')
os.system('rm plot.tmp')
os.system('cp output_t_y.dat plot.tmp')
os.system("gnuplot -e " + '"cd %s"' % dir)
os.system("gnuplot 0gnuplot_spectra1.plt")
os.system("mv printme.png traj.png")

os.system('cp output_t_dnp.dat plot.tmp')
os.system("gnuplot -e " + '"cd %s"' % dir)
os.system("gnuplot 0gnuplot_spectra1.plt")
os.system("mv printme.png dnp.png")

os.system('cp output_t_vo.dat plot.tmp')
os.system("gnuplot -e " + '"cd %s"' % dir)
os.system("gnuplot 0gnuplot_spectra1.plt")
os.system("mv printme.png vo.png")


#### END
