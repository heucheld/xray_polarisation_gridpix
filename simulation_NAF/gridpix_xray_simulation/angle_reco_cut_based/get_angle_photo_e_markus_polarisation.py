#!/usr/bin/python

#

# Load some packages
from __future__ import division

import numpy as np
import sys
import os
from array import array
import h5py


####----####
# Stuff to bypass hardcoded things like paths and names
enter_runnumber="10"

####----####

# --------------------------------------------------------------------
# USER DEFINED FUNCTIONS
# --------------------------------------------------------------------


def custom_zip_2(a, b):
    # Check if a and b are not already lists; if not, convert them to lists
    if not isinstance(a, list):
        a = [a]
    if not isinstance(b, list):
        b = [b]

    # Use the built-in zip function with the modified lists
    result = list(zip(a, b))

    return result

##------------------------------------------------##

def custom_zip_3(a, b, c):
    # Check if a and b and c are not already lists; if not, convert them to lists
    if not isinstance(a, list):
        a = [a]
    if not isinstance(b, list):
        b = [b]
    if not isinstance(c, list):
        c = [c]
    # Use the built-in zip function with the modified lists
    result = list(zip(a, b, c))

    return result

##------------------------------------------------##

def single_element_to_list(a):
    if not isinstance(a, list):
        a = [a]
    return(a)


'''
    Calculates the centralized (i, j)-moment
        input: two arrays containing the x- and y-positions of the cluster that needs to be analysed, chargecenter of the cluster in x and y direction, i and j
        output: value of the moment
'''
def calculatemuij(pos_x,pos_y,charge,mean_x,mean_y,i,j):
    result = 0
    pos_x=[x/256*14 for x in single_element_to_list(pos_x)] # convert pixel to cm
    pos_y=[x/256*14 for x in single_element_to_list(pos_y)]
    pos_x=[pow(x-mean_x,i) for x in single_element_to_list(pos_x)] # calculate distance from center of the cloud, and pow
    pos_y=[pow(x-mean_y,j) for x in single_element_to_list(pos_y)]
    res = [a*b*c for a,b,c in zip(pos_x,pos_y,charge)] # multply
    result = np.sum(res) # sum
    return result

'''
    calculates the third momentum (screwness) of the given data points (datax,datay) along the major principal axis, which is described by the rotation angle phi
        input: datapoints coordinates and charge datax,datay,datac; rotationale angle of major principal aixs phi in range of [-pi/2,pi/2] with 0 in x direction
        output: value of the third momentum relativ to that axis
'''
def thirdmoment(datax,datay,datac,phi):
    xstrich = [x*np.cos(-phi)-y*np.sin(-phi) for x,y in zip(datax,datay)]
    meanxstrich = np.sum([x*c for x,c in zip(xstrich,datac)])/np.sum(datac)
    return np.sum([pow(x-meanxstrich,3)*c for x,c in zip(xstrich,datac)])

'''
    calculates the root mean square of the distance from the major principal axis
        input: datapoints coordinates and charge datax,datay,datac; rotationale angle of major principal aixs phi in range of [-pi/2,pi/2] with 0 in x direction
        output: root mean square of the distance from the major principal axis
'''
def rms(datax,datay,datac,phi):
    xstrich = [x*np.cos(-phi-np.pi/2)-y*np.sin(-phi-np.pi/2) for x,y in zip(datax,datay)]
    meanxstrich = np.sum([x*c for x,c in zip(xstrich,datac)])/np.sum(datac)
    valuerms = np.sqrt(np.sum([pow(x-meanxstrich,2) for x in xstrich])/len(xstrich))*14/256
    return valuerms

'''
    Calculates the rotation angle of a given cluster, following the one-stage reconstruction described in the paper of Kitaguchi
        input: arrays containing the x and y-position and the charge of the cluster
        output: rotation angle phi in range of [-pi/2,pi/2] where the angle goes against the clock and 0 corresponds to a orientation in x direction,
            and the rotation angle phi_twopi in range of [-pi,pi] where the angle goes against the clock and 0 corresponds to a orientation in x direction
    With option center, the direction is not determined via screwness, but instead the direction is chosen that points away from the given beamspot (in mm)
    Dafult: Screwness
'''
def onestage(datax,datay,datac,center = False,beam_x = 0,beam_y = 0):

    # print(datax)
    # print(datac)
    # print(x*c for x,c in zip(np.array(datax),np.datac))
    meanxp = np.sum([x*c for x,c in zip(datax,datac)])/np.sum(datac)
    meanyp = np.sum([x*c for x,c in zip(datay,datac)])/np.sum(datac)

    meanx = meanxp*14/256
    meany = meanyp*14/256

    mu11 = calculatemuij(datax,datay,datac,meanx,meany,1,1)
    mu20 = calculatemuij(datax,datay,datac,meanx,meany,2,0)
    mu02 = calculatemuij(datax,datay,datac,meanx,meany,0,2)

    phi = 0.5*np.arctan2(2*mu11,(mu20-mu02))

    #Erweiterung auf +-pi
    if not center:
        if thirdmoment(datax,datay,datac,phi) > 0:
            if phi>0:
                phi_twopi = -np.pi + phi
            else:
                phi_twopi = np.pi + phi
        else:
            phi_twopi = phi
    else:
        # Calculate alpha
        if (meanx-beam_x) > 0:
            alpha = np.arctan2(meany-beam_y,meanx-beam_x)
        elif (meany-beam_y) > 0:
            alpha = np.pi/2 + np.arctan2(np.abs(meanx-beam_x),meany-beam_y)
        else:
            alpha = -np.pi/2 - np.arctan2(np.fabs(meanx-beam_x),np.fabs(meany-beam_y))
        # Adapt phi, so that the angle between phi and alpha is smaller than 90 degree
        if (phi > (np.pi/2) and alpha < (-np.pi/2)) or (phi < (-np.pi/2) and alpha > (np.pi/2)): # if difference goes over the 0,2pi border
            if (np.fabs(alpha-phi)<(3*np.pi/2)):
                if phi > 0:
                    phi_twopi = phi - np.pi
                else:
                    phi_twopi = np.pi + phi
        elif (np.fabs(alpha-phi)>(np.pi/2)):
            if phi > 0:
                phi_twopi = phi - np.pi
            else:
                phi_twopi = np.pi + phi
        else:
            phi_twopi = phi


    return phi,phi_twopi

'''
    Calculates the rotation angle of a given cluster, assuming each track startet exactly at the given beam spot -> I DON'T RECOMEND USING THIS, AS IT DOES NOT IMPROVE RESULTS
        input: arrays containing the x and y-position and the charge of the cluster
        output: rotation angle phi in range of [-pi/2,pi/2] where the angle goes against the clock and 0 corresponds to a orientation in x direction,
            and the rotation angle phi_twopi in range of [-pi,pi] where the angle goes against the clock and 0 corresponds to a orientation in x direction
'''
def onestage_center(datax,datay,datac,x_center,y_center):

    meanxp = np.sum([x*c for x,c in zip(datax,datac)])/np.sum(datac)
    meanyp = np.sum([x*c for x,c in zip(datay,datac)])/np.sum(datac)

    meanx = meanxp*14/256
    meany = meanyp*14/256

    mu11 = calculatemuij(datax,datay,datac,x_center,y_center,1,1)
    mu20 = calculatemuij(datax,datay,datac,x_center,y_center,2,0)
    mu02 = calculatemuij(datax,datay,datac,x_center,y_center,0,2)

    phi = 0.5*np.arctan2(2*mu11,(mu20-mu02))

    #Erweiterung auf +-pi
    if thirdmoment(datax,datay,datac,phi) > 0:
        if phi>0:
            phi_twopi = -np.pi + phi
        else:
            phi_twopi = np.pi + phi
    else:
        phi_twopi = phi


    return phi,phi_twopi

'''
    Calculates the rotation angle of a given cluster, following the two-stage reconstruction described in the paper of Kitaguchi
        input: arrays containing the x and y-position and the charge of the cluster;
            optional: the angle of the onestagereconstruction if allready callculated -> if not given it is callculated here
        output: rotation angle phi in range of [-pi/2,pi/2] where the angle goes against the clock and 0 corresponds to a orientation in x direction,
            charge center of the half of wich the angle was callculated
    With option center, instead of the screwness, the part of the track that is closer to the beamspot (given by beam_x and beam_y in mm) is used as beginning of the track.
    Default: Screwness
'''
def twostage(datax,datay,datac,angle = 100,center = False, beam_x = 0, beam_y = 0):

    # Variables that can be calculated if the codepieces are included that are know commented out
    rmsanfang, rmsende, phiende, phiende_twopi = 0, 0, 0, 0

    angle_onepi = 0.
    if angle == 100:
        angle_onepi,angle = onestage(datax,datay,datac)

    meanxp = np.sum([x*c for x,c in zip(datax,datac)])/np.sum(datac)
    meanyp = np.sum([x*c for x,c in zip(datay,datac)])/np.sum(datac)

    meanx = meanxp*14/256
    meany = meanyp*14/256

    cutx_1 = array('d')
    cuty_1 = array('d')
    cutc_1 = array('d')
    cutx_2 = array('d')
    cuty_2 = array('d')
    cutc_2 = array('d')

    # divide cluster along the minor axis through the charge center
    if angle < 0:
        cutx_1 = [x for x,y in zip(datax,datay) if y <= ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp)]
        cuty_1 = [y for x,y in zip(datax,datay) if y <= ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp) ]
        cutc_1 = [c for x,y,c in zip(datax,datay,datac) if y <= ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp) ]
        cutx_2 = [x for x,y in zip(datax,datay) if y > ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp) ]
        cuty_2 = [y for x,y in zip(datax,datay) if y > ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp) ]
        cutc_2 = [c for x,y,c in zip(datax,datay,datac) if y > ((x-meanxp)*np.tan(np.pi/2+angle)+meanyp) ]

    else:
        cutx_1 = [x for x,y in zip(datax,datay) if y > (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]
        cuty_1 = [y for x,y in zip(datax,datay) if y > (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]
        cutc_1 = [c for x,y,c in zip(datax,datay,datac) if y > (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]
        cutx_2 = [x for x,y in zip(datax,datay) if y <= (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]
        cuty_2 = [y for x,y in zip(datax,datay) if y <= (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]
        cutc_2 = [c for x,y,c in zip(datax,datay,datac) if y <= (meanyp-(x-meanxp)*np.tan(np.pi/2-angle))]

    rmsanfang = 0
    rmsende = 0

    # Select one half for angle callculation

    counter = 0

    if center: # The center of wich half is closer to the beamspot?
        phi, phi_twopi = onestage(cutx_2,cuty_2,cutc_2,True,beam_x,beam_y)
        #phi, phi_twopi = onestage_center(cutx_2,cuty_2,cutc_2,beam_x,beam_y)
        #phiende, phiende_twopi = onestage(cutx_1,cuty_1,cutc_1,True,146.33*14/256,125.89*14/256)
        meanx_two = np.sum([x*c for x,c in zip(cutx_2,cutc_2)])/np.sum(cutc_2)*14/256
        meany_two = np.sum([x*c for x,c in zip(cuty_2,cutc_2)])/np.sum(cutc_2)*14/256
        #rmsende = rms(cutx_1,cuty_1,cutc_1,phi)
        #rmsanfang = rms(cutx_2,cuty_2,cutc_2,phi)
        cutx, cuty, cutc = cutx_2,cuty_2,cutc_2
    else: # Screwness
        phi, phi_twopi = onestage(cutx_2,cuty_2,cutc_2)
        #phi, phi_twopi = onestage_center(cutx_2,cuty_2,cutc_2,beam_x,beam_y)
        #phiende, phiende_twopi = onestage(cutx_1,cuty_1,cutc_1)
        meanx_two = np.sum([x*c for x,c in zip(cutx_2,cutc_2)])/np.sum(cutc_2)*14/256
        meany_two = np.sum([x*c for x,c in zip(cuty_2,cutc_2)])/np.sum(cutc_2)*14/256
        #rmsanfang = rms(cutx_1,cuty_1,cutc_1,phi)
        #rmsende = rms(cutx_2,cuty_2,cutc_2,phi)
        cutx, cuty, cutc = cutx_2,cuty_2,cutc_2

    # Correction of direction, so that it corresponds to the direction calculated in the first reconstruction step
    #print angle
    #print phi_twopi
    if (phi_twopi > (np.pi/2) and angle < (-np.pi/2)) or (phi_twopi < (-np.pi/2) and angle > (np.pi/2)):
        if (np.fabs(angle-phi_twopi)<(3*np.pi/2)):
            if phi_twopi > 0:
                phi_twopi = phi_twopi - np.pi
            else:
                phi_twopi = np.pi + phi_twopi
    elif (np.fabs(angle-phi_twopi)>(np.pi/2)):
        if phi_twopi > 0:
            phi_twopi = phi_twopi - np.pi
        else:
            phi_twopi = np.pi + phi_twopi

    # Same for the end part
    '''if (phiende_twopi > (np.pi/2) and angle < (-np.pi/2)) or (phiende_twopi < (-np.pi/2) and angle > (np.pi/2)):
        if (np.fabs(angle-phiende_twopi)<(3*np.pi/2)):
            if phiende_twopi > 0:
                phiende_twopi = phiende_twopi - np.pi
            else:
                phiende_twopi = np.pi + phiende_twopi
    elif (np.fabs(angle-phiende_twopi)>(np.pi/2)):
        if phiende_twopi > 0:
            phiende_twopi = phiende_twopi - np.pi
        else:
            phiende_twopi = np.pi + phiende_twopi'''

    # Divide first half again, if enough pixel and excentricity are there
    if len(cutx)>50 and rms(cutx,cuty,cuty,phi-np.pi/2)/rms(cutx,cuty,cuty,phi) > 2:
        return twostage(cutx,cuty,cutc,phi_twopi,True,beam_x,beam_y) # True/False does not make any difference here

    return phi, phi_twopi, meanx_two, meany_two, rmsanfang, rmsende, phiende, phiende_twopi, cutx, cuty

# --------------------------------------------------------------------
# DATA HANDLING
# --------------------------------------------------------------------

if(len(sys.argv)!=3):
    print("Please enter the datapath first an then choose 0 for an angular range from -pi/2 to pi/2 and 1 for range -pi to pi.\n")
else:
    twopi = sys.argv[2]

    # Get the HDF5 file of interest
    run = sys.argv[1]
    if run.endswith('h5'):
        datafile = os.path.basename(run)
    else:
        print("Please choose a correct data file")

    # Open the corresponding datafile
    f = h5py.File(run, 'r+')
    filename = datafile.replace('.h5', '')
    runnumber = enter_runnumber

    print("File: "+str(f))
    print("Filename: "+str(filename))
    print("Run number: "+str(runnumber))

    ###!!Hardcoded name issues!!##

    # Get the raw-data sets on which the cuts have to be applied
    hits = f.get('reconstruction/run_' + runnumber + '/chip_0/hits')[:]
    centerx = f.get('reconstruction/run_' + runnumber + '/chip_0/centerX')[:]
    centery = f.get('reconstruction/run_' + runnumber + '/chip_0/centerY')[:]
    eventnumber = f.get('reconstruction/run_' + runnumber + '/chip_0/eventNumber')[:]
    eventnumber_original = f.get('reconstruction/run_' + runnumber + '/eventNumber')[:]
    timestamp = f.get('reconstruction/run_' + runnumber + '/timestamp')[:]
    charge = f.get('reconstruction/run_' + runnumber + '/chip_0/charge')[:]
    posx = f.get('reconstruction/run_' + runnumber + '/chip_0/x')[:]
    posy = f.get('reconstruction/run_' + runnumber + '/chip_0/y')[:]
    ecc = f.get('reconstruction/run_' + runnumber + '/chip_0/eccentricity')[:]

    angle = array ('d')
    angle_twopi = array ('d')
    for nummer in range(len(centerx)):
        # rawx = np.array(posx[nummer][0], dtype=np.float64)
        # rawy = np.array(posy[nummer][0], dtype=np.float64)
        # rawc = np.array(charge[nummer][0], dtype=np.float64)
        rawx = np.array(posx[nummer], dtype=np.float64)
        rawy = np.array(posy[nummer], dtype=np.float64)
        rawc = np.array(charge[nummer], dtype=np.float64)

        # print(rawx)
        # print(rawy)
        # print(rawc)

        phi,phi_twopi = onestage(rawx,rawy,rawc,False,145.28*14/256,125.55*14/256)

        angle.append(phi)
        angle_twopi.append(phi_twopi)

    if(twopi == '0'):
        f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_onestate_screw', data=angle)
    else:
        f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_onestate_screw', data=angle_twopi)

    # Zweistufig

    angletwo = array('d')
    angletwo_twopi = array('d')
    meanx2 = array('d')
    meany2 = array('d')
    rmsa = array('d')
    rmse = array('d')
    angleende = array('d')
    angleende_twopi = array('d')

    x_start_list = []
    y_start_list = []

    for i in range(len(centerx)):

        rawx = np.array(posx[i], dtype=np.float64)
        rawy = np.array(posy[i], dtype=np.float64)
        rawc = np.array(charge[i], dtype=np.float64)

        phi, phi_twopi, meanx, meany, rmsanfang, rmsende, phiende, phiende_twopi, cutx, cuty = twostage(rawx,rawy,rawc,angle_twopi[i],False,145.28*14/256,125.55*14/256)

        x_start_list.append(cutx)
        y_start_list.append(cuty)

        angletwo.append(phi)
        angletwo_twopi.append(phi_twopi)
        meanx2.append(meanx)
        meany2.append(meany)
        rmsa.append(rmsanfang)
        rmse.append(rmsende)
        angleende.append(phiende)
        angleende_twopi.append(phiende_twopi)

    liste_x = np.array(x_start_list)
    liste_y = np.array(y_start_list)

    #Print final array with reconstructed angles after 2-step reconstruction
    print(angletwo_twopi)

    if(twopi=='0'):
        f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_twostate_screw', data=angletwo)
        #f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_end', data=angleende)
    else:
        f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_twostate_screw_2_alle', data=angletwo_twopi)
        #f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/angle_end', data=angleende_twopi)
    f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/centerx_two_screw', data=meanx2)
    f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/centery_two_screw', data=meany2)

    dt = h5py.special_dtype(vlen=np.dtype('float64'))
    f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/x_start_screw', (len(liste_x),), dtype=dt)
    f['reconstruction/run_' + runnumber + '/chip_0/x_start_screw'][...] = liste_x

    f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/y_start_screw', (len(liste_y),), dtype=dt)
    f['reconstruction/run_' + runnumber + '/chip_0/y_start_screw'][...] = liste_y

    #f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/rmsanfang', data=rmsa)
    #f.create_dataset('reconstruction/run_' + runnumber + '/chip_0/rmsende', data=rmse)'''
