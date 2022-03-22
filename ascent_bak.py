#!/usr/bin/python
# -*- coding: utf-8 -*-
# PROGRAMMA DI ANALISI ASCENT - ROBERTO S. PINNA 2015

import string, sys, os, subprocess, math, numpy
dir="'"+subprocess.check_output("pwd", shell=True)+"'"		#importa la directory corrente per gnuplot
dir = str.join("", dir.splitlines())
print dir

####### PARAMETERS
Rt=6371000.0	# raggio terra m
g=9.80665	# acc grav m/s^2
Ma=0.0289644	# molar mass air kg/mol
ra=8.3144598	# gas constant
temp0=288.15	# room temp K
cx=0.8		# drag coefficient for a cilinder
A=59.0		# aerodyn surface m^2
ro0=1.225	# initial air density kg/m^3

M0=109000.0	# shuttle full mass kg
M1tank=180000.0	# Booster empty mass kg 
M1=1000000.0	# booster fuel mass kg
M2tank=26500.0	# Tank empty mass kg
M2=730000.0	# booster fuel mass kg
F1=25000000.0	# booster N
F2=5250000.0	# SSME N
tf1=127.0	# durata booster s
tf2=499.0	# durata SSME s
pitch0=3.14159/2.0	# inclinaz rad
roll=140.0  # rate

vx=0.0		# hor speed m/s
vy=0.0		# vert speed m/s
v=0.0		# speed magnitude m/s
vo0=463.3	# initial orbital speed m/s
vo_max=7966.105205 # equilibrium orbital speed m/s
t=0.0		# var indip s
y=0.0		# zero alt m
yf=110000.0	# max alt m


###### INITIALIZE
def x_func(x1,vx,Hacc,t1):
	x=x1+vx*(t-t1)+0.5*Hacc*((t-t1)**2)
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

def pitch_func(t):
	p = pitch0*math.exp(-t/roll)  #*tf1/(tf1+t)
	return p	

def mass_func(t):
	if t <= tf1:
		M=(M0+M1tank+M2tank)+M1*(1-t/tf1)+M2*(1-t/tf2)
	if t > tf1 and t <= tf2:
		M=(M0+M2tank)+M2*(1-t/tf2)	
	if t > tf2:
		M=M0
	return M	

def ro_func(y):	# funz densita atmosferica
	ro=ro0*math.exp(-(g*Ma*(y))/(ra*temp0))
	return ro
#print ro_func(y)

def v_func(vx,vy):	# modulo velocità atmosferica totale
	v=(vx**2+vy**2)**0.5
	return v
#print v_func(vx,vy)

def Fa_func(y,v):	# forza attrito viscoso
	Fa=0.5*cx*A*(ro_func(y))*(v**2)
	return Fa
#print Fa_func(y,v)

def greal_func(vx,y):	# equilibrio orbitale
	greal=((vx+vo0)**2)/(Rt+y)-g
	return greal
#print greal_func(vx,yf)

def Hacc_func(y,vx,vy,M,pitch):
	if vx > 0:	
		Hacc=((F1+F2)*math.cos(pitch))/M-Fa_func(y,vx)/M
	if vx < 0:
		Hacc=((F1+F2)*math.cos(pitch))/M+Fa_func(y,vx)/M
	return Hacc
#print Hacc_func(y,vx,v,M0,pitch)

def Vacc_func(y,vx,vy,M,pitch):
	if vy > 0:	
		Vacc=greal_func(vx,y)+((F1+F2)*math.sin(pitch))/M-Fa_func(y,vy)/M
	if vy < 0:
		Vacc=greal_func(vx,y)+((F1+F2)*math.sin(pitch))/M+Fa_func(y,vy)/M
	return Vacc
#print Vacc_func(y,vx,vy,M0,pitch)

######## MAIN
t1=0.0
x1=0.0
y1=0.0
vx1=0.0
vy1=0.0
ax1=0.0
ay1=0.0

output_t_y = file("output_t_y.dat", 'w')		#imposta file del nuovo file sorgente

for t in range(0,1001):
	if t > tf1:
		F1=0.0
	if t > tf2:
		F2=0.0
	pitch = pitch_func(t)
	M = mass_func(t)
	ax = Hacc_func(y1,vx1,vy1,M,pitch)
	ay = Vacc_func(y1,vx1,vy1,M,pitch)
	vx = vx_func(vx1,ax,t1)
	vy = vy_func(vy1,ay,t1)
	x = x_func(x1,vx,ax,t1)
	y = y_func(y1,vy,ay,t1)
	Fa = Fa_func(y,vx)
	ro = ro_func(y)
	vo = vx + vo0	
	t1=t
	x1=x
	y1=y
	vx1=vx
	vy1=vy
	ax1=ax
	ay1=ay
	print str(t) + " x" + str(x) + " y" + str(y) + " vo" + str(vo) + " vy" + str(vy) + " ax"+str(ax) + " ay" + str(ay) + " p" + str(pitch*180/3.1416) + " Fa" + str(Fa) + " ro" + str(ro)
	if y < -1:
		print "##### CRASH CRASH CRASH #####"
		break
	if y > yf:
		print "##### OVERSHOOT #####"
		#break
	output_t_y.write(str(t) + "	" + str(y) + '\n')
	
output_t_y.close()
os.system('touch plot.tmp')
os.system('rm plot.tmp')
os.system('cp output_t_y.dat plot.tmp')
os.system("gnuplot -e " + '"cd %s"' % dir)
os.system("gnuplot 0gnuplot_spectra1.plt")
