# -*- coding: utf-8 -*-
"""
Created on Sat Feb 19 17:53:50 2022

@author: roberto
"""

import math
import numpy as np
import module.aircraft as ac

class CONST(object):
    __slots__ = ()
    Rt=6371000.0    # raggio terra m
    g=9.80665    # acc grav m/s^2
    Ma=0.0289644    # molar mass air kg/mol
    ra=8.3144598    # gas constant
    temp0=288.15    # room temp K
    ro0=1.225    # initial air density kg/m^3
    vo0=463.3    # equatorial orbital speed m/s
    Gg = 6.6743e-11     # universal gravity constant
    Mt = 5.972e24  # earth mass, kg

class dynamic():
    def __init__(self):
        self.CONST = CONST()
        self.ACS = ac.specs()
    
    #### BASIC
    def ro_func(self, y):    # funz densita atmosferica
        ro= self.CONST.ro0 * math.exp(-(self.CONST.g* self.CONST.Ma *(y))/(self.CONST.ra* self.CONST.temp0))*math.exp(-y**2/60000.0**2)
        return ro
    
    def v_func(self, vx,vy):    # modulo velocità atmosferica totale
        v=(vx**2+vy**2)**0.5
        return v
    
    def Fa_func(self, y, v):    # forza attrito viscoso
        A = self.ACS.A0 + self.ACS.A1 + self.ACS.A2         # SUPERFICIE AERODINAMICA TOTALE
        Fa = 0.5 * self.ACS.cx * A *(self.ro_func(y))*(v**2)
        return Fa
    
    def mass_func(self, t):       # variazione della massa durante il volo
        M1_ = self.ACS.M1*(1-t/self.ACS.tf1)
        M2_ = self.ACS.M2*(1-t/self.ACS.tf2)
        M = (self.ACS.M0+ self.ACS.M1tank+ self.ACS.M2tank) + M1_ + M2_
        return M
    
    def greal_func(self, vx,y):    # equilibrio orbitale
        greal=((vx+ self.CONST.vo0)**2)/(self.CONST.Rt+y) - self.CONST.g
        return greal
    
    #### FUNZIONI DINAMICHE DIFFERENZIALI
    def velo_ode(self, vx,vy,Hacc,Vacc,t):
        dxdt = vx + Hacc*t         # eq differenz della vx
        dydt = vy + Vacc*t      # eq differenz della vy
        return dxdt, dydt
    
    def acc_ode(self, y,vx,vy,M,pitch):
        dvxdt= ((self.ACS.F1+ self.ACS.F2)*math.cos(pitch))/M - np.sign(vx)*self.Fa_func(y,vx)/M
        dvydt= self.greal_func(vx,y)+((self.ACS.F1 + self.ACS.F2)*math.sin(pitch))/M - np.sign(vx)*self.Fa_func(y,vy)/M
        return dvxdt, dvydt
    ####
    
    def ode_xy(t, y0, k, g):
        #print( t, y0, k, g )
        x, vx, ax , y, vy, ay, M = y0
        #k4 , k5,k6 = [0]*3
        print(t)
        dxdt = lambda vx: vx
        dvxdt = lambda: - np.sign(vx)*k*(vx**2)
        daxdt = lambda: - np.sign(vx)*k*2*vx*ax
        dydt = lambda vy: vy
        dvydt = lambda vy: g - np.sign(vy)*k*(vy**2) + np.exp(1/y)
        daydt = lambda vy,ay: - np.sign(vy)*np.abs(k*2*vy*ay) + np.exp(1/y)*(-vy/(y**2))
        dMdt = lambda: -0.1
        
        dFdt = [dxdt(vx), dvxdt(), daxdt(), dydt(vy), dvydt(vy), daydt(vy,ay), dMdt()]     # dx/dt, dv/dt, da/dt derivati rispetto al tempo
        return dFdt  #, dvdt

    #### AUTOPILOT
    def pitch_func(self, t, y,mark1):
        if t <= 2:
            p = (self.ACS.pitch0/9*9)
            mark=1
        elif t > 2 and vy <= vy_max and mark1==1:     
            p = (self.ACS.pitch0/9*9)*((1+(math.atan(vx/(vy+1)-1)/pitch0))**16) 
            mark=1
        elif t <=125 and mark1<3:
            p = (self.ACS.pitch0/9*1.5)
            mark=2
        elif mark1<3: #and y < yf:         and vy > -1 
            #p = (pitch0/9*9)*(1-(y/(1.765*yf))**0.5)
            p = (self.ACS.pitch0/9*3.95)*(self.greal_func(vx,y)/self.CONST.g)**2    #(1-math.exp((-1-math.log((greal_func(vx,y)/g)**2))))     y/(0.8*yf)/    
            mark=2
        #if y >= yf or mark1==3: # or vy <= -1
            #p = pitch0/2*(1-math.atan(vy/roll2)/pitch0)
        #    p = 0		
        #	mark=3
        return p,mark
    ####
    
    
    
    #### FUNZIONI DINAMICHE INTEGRALI
    def x_func(x1,vx,Hacc,t1):
        x= x1+vx*(t-t1)+0.5*Hacc*((t-t1)**2)       # formato integrale della posizione
        return x    
    
    def y_func(y1,vy,Vacc,t1):
        y=y1+vy*(t-t1)+0.5*Vacc*((t-t1)**2)
        return y
    
    def vx_func(vx1,Hacc,t1):
        vx = vx1+Hacc*(t-t1)
        return vx
    
    def vy_func(vy1,Vacc,t1):
        vy = vy1+Vacc*(t-t1)
        return vy
    
    def Hacc_func(y,vx,vy,M,pitch):
        if vx >= 0:    
            Hacc=((F1+F2)*math.cos(pitch))/M - np.sign(vx)*Fa_func(y,vx)/M
        return Hacc
    
    def Vacc_func(y,vx,vy,M,pitch):
        Vacc=greal_func(vx,y)+((F1+F2)*math.sin(pitch))/M- np.sign(vy)*Fa_func(y,vy)/M
        return Vacc