"""Independent mass-scaled 1D spectra for the separable Neumann benchmark."""
import math

import numpy as np


def spectrum(axis):
    gap = np.diff(axis)
    vol = (np.r_[0., gap]+np.r_[gap, 0.])/2
    d = np.diff(np.eye(len(axis)), axis=0)/np.sqrt(vol)
    rates, vectors = np.linalg.eigh((d.T/gap) @ d)
    rates[0] = 0.
    return rates, vectors/np.sqrt(vol[:, None]), vectors.T*np.sqrt(vol)


def discrete(nx, ny, ratio, ratio_y=1):
    x = np.r_[0., np.linspace(1/(ratio*nx), 1., nx)]
    y = np.r_[0., np.linspace(1/(ratio_y*ny), 1., ny)] if ratio_y != 1 else np.linspace(0., 1., ny+1)
    return discrete_axes(x, y)


def discrete_axes(x, y, rotate=False):
    rx, sx, ux = spectrum(x)
    ry, sy, uy = spectrum(y)
    t = 1/64
    decay = (ry[:, None]+rx)*t
    if rotate:
        x, y = 1-x, 1-y
    def modes(time):
        return sum(a*math.exp(-math.pi**2*(i*i+j*j)*time)*
                   np.outer(np.cos(j*np.pi*y), np.cos(i*np.pi*x))
                   for i, j, a in ((1, 1, 1.), (3, 2, .1), (2, 0, .05)))
    coeff = uy @ modes(0.) @ ux.T
    exact = modes(t)
    def solution(n, backward, offset=0):
        # Result excludes the uniform offset 1+0.25*t, common to all methods.
        if backward:
            factor = np.exp(-(n-offset)*np.log1p(decay/n))
        else:
            factor = (1-decay/n)**(n-offset)
        return sy @ (coeff*factor) @ sx.T
    return solution, exact


def predictor(nx, ny, ratio):
    solution, exact = discrete(nx, ny, ratio)

    def error(n, backward):
        return float(np.max(np.abs(solution(n, backward)-exact)))
    return error


def select(error, budget):
    for n in range(1, 2049):
        if error(n, True) <= budget:
            return n
    raise ValueError("no admissible step count in the search interval")
