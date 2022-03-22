# -*- coding: utf-8 -*-
"""
Created on Sat Feb 19 18:56:23 2022

@author: roberto
"""

####### Aircraft PARAMETERS

class specs(object):
    __slots__ = ()
    cx=1.4        # drag coefficient 
    A0=59.0        # shuttle aerodyn surface m^2
    A1=10.8        # booster aerodyn surface m^2
    A2=55.4        # tank aerodyn surface m^2
    M0=110000.0    # shuttle full mass kg
    M1tank=180000.0    # Booster empty mass kg 
    M1=1005000.0    # booster fuel mass kg
    M2tank=26500.0    # Tank empty mass kg
    M2=730000.0    # booster fuel mass kg
    F1=24160000.0    # booster N
    F2=6300000.0    # SSME N
    tf1=125.0    # durata booster s
    tf2=499.0    # durata SSME s
    yf=1.0e5    #  insertion altitude m [not below 100 km or above 230km]
    vy_max = 650
    pitch0=3.14159/2.0    # inclinaz iniziale, rad
    roll1=0.5*(yf)**0.5     # controllo verticale fase 1: max ascent speed m/s
    roll2=0.500    # controllo verticale fase 2: vertical speed deviation m/s