import numpy as np
from datetime import datetime
import os
import logging
import datetime as dt
import sys
from astropy import constants as const
from astropy import units as u
from scipy.integrate import quad
from scipy.interpolate import interp1d

from tdpy.dynamics import pericenter_distance
from tdpy.exoplanet import orbital_period_from_gravitational_parameter as _orbital_period_kernel
from tdpy.formatting import format_numeric_values
from tdpy.statistics import finite_pair_mask, scaled_fraction, sum_of_products
from .initial_mass_function import kroupa_imf_continuous, kroupa_imf_normalization


def mass_transfer_ce_masks(event_ids, first_events, last_events, common_envelope_ids):
    """Return non-CE and CE membership masks for first and last transfer events."""
    first_ids = event_ids * first_events
    last_ids = event_ids * last_events
    return (np.isin(first_ids, common_envelope_ids, invert=True),
            np.isin(first_ids, common_envelope_ids),
            np.isin(last_ids, common_envelope_ids, invert=True),
            np.isin(last_ids, common_envelope_ids))


def single_black_hole_masks(primary, secondary):
    """Return masks for binaries with a black hole in exactly one component."""
    return ((primary == 14) & (secondary != 14),
            (primary != 14) & (secondary == 14))


def print_system_population_counts(start_time, systems, transfer_masks, primary_bh_masks, secondary_bh_masks,
                                   outcome_masks, printer=print):
    """Print the initial system and mass-transfer population counts."""
    printer(f'Run : {start_time}')
    printer(f"Number of systems: {len(systems['MASSZAMSSP1'])}")
    printer(f'Number of systems forming MT (via SP STATUS): {np.sum(transfer_masks[0])}')
    printer(f'Number of systems forming MT (via MT mass): {np.sum(transfer_masks[1])}')
    printer(f'Number of primary mass BHs (SP):  {np.sum(primary_bh_masks[0])}')
    printer(f'Number of primary mass BHs (MT): {np.sum(primary_bh_masks[1])}')
    printer(f'Number of secondary mass BHs (SP): {np.sum(secondary_bh_masks[0])}')
    printer(f'Number of secondary mass BHs (MT): {np.sum(secondary_bh_masks[1])}')
    printer(f'Number of unbound binaries (SP): {np.sum(outcome_masks[0])}')
    printer(f'Number of double compact objects (SP): {np.sum(outcome_masks[1])}')
    printer(f'Number of mergers (SP): {np.sum(outcome_masks[2])}')


def print_white_dwarf_counts(transfer, printer=print):
    """Print pre- and post-transfer counts for each white-dwarf type."""
    for component, name in ((1, 'primary'), (2, 'secondary')):
        for phase in ('pre', 'pst'):
            for label, stellar_type in (('HeWD', 10), ('COWD', 11), ('ONeWD', 12)):
                count = np.sum([transfer[f'STELLARTYPE{phase.upper()}MT{component}'] == stellar_type])
                printer(f'Number of {name} {label} ({phase} MT) :  {count}')


def print_black_hole_main_sequence_counts(pre_primary, pre_secondary, post_primary, post_secondary, last_events,
                                          printer=print):
    """Print pre-, post-, and last-transfer BH-MS and MS-BH event counts."""
    for label, mask in (('BH-MS', pre_primary), ('MS-BH', pre_secondary)):
        printer(f'Number of {label} binaries (pre MT): {np.sum(mask)}')
    for label, mask in (('BH-MS', post_primary), ('MS-BH', post_secondary)):
        printer(f'Number of {label} binaries (pst MT):  {np.sum(mask)}')
    for label, mask in (('BH-MS', post_primary), ('MS-BH', post_secondary)):
        printer(f'Number of {label} binaries (pst last MT):  {sum_of_products(mask, last_events)}')


def print_post_transfer_orbital_summary(population, printer=print):
    """Print retained maximum and mean post-transfer orbital quantities."""
    for label, reducer, key in (
        ('max Orbital period in days masuda:', 'max', 'OP_mainpstTlimmasudamsk'),
        ('mean Orbital period in days masuda:', 'mean', 'OP_mainpstTlimmasudamsk'),
        ('max semimajor axis in au masuda:', 'max', 'Semax_mainpstTlimmasudamsk'),
        ('max orbital period in days:', 'max', 'OP_mainpstTlimmsk'),
        ('mean orbital period in days:', 'mean', 'OP_mainpstTlimmsk'),
        ('max semimajor axis in au:', 'max', 'Semax_mainpstTlimmsk'),
    ):
        printer(label, getattr(np, reducer)(population[key]))


def print_post_transfer_period_counts(masks, last_events, mainsequence_pst=None, *, include_mainsequence=True,
                                      printer=print):
    """Print retained post-transfer period-cut counts."""
    printer('Number of systems past last MT with Orbital period less than 30 days:',
            sum_of_products(masks['MASKPSTMTORBPER_masuda'], last_events))
    printer('Number of systems past last MT with orbital period less than 70 days:',
            sum_of_products(masks['MASKPSTMTORBPER'], last_events))
    if include_mainsequence:
        printer('Number of bhms past last MT with Orbital period less than 30 days:',
            sum_of_products(masks['MASKPSTMTORBPER_masuda'], mainsequence_pst))
        printer('Number of bhms past last MT with orbital period less than 70 days:',
            sum_of_products(masks['MASKPSTMTORBPER'], mainsequence_pst))


def print_black_hole_main_sequence_cut_counts(condition, pre_cut, post_cut, pre_masks, post_masks, last_events,
                                              printer=print):
    """Print BH-MS and MS-BH counts for a named pre/post transfer cut."""
    if pre_cut is not None:
        for label, mask in zip(('BH-MS', 'MS-BH'), pre_masks):
            printer(f'Number of systems with {condition} {label} binaries (pre MT):  {sum_of_products(pre_cut, mask)}')
    for label, mask in zip(('BH-MS', 'MS-BH'), post_masks):
        printer(f'Number of systems with {condition} {label} binaries (pst MT):  {sum_of_products(post_cut, mask)}')
    for label, mask in zip(('BH-MS', 'MS-BH'), post_masks):
        printer(f'Number of systems with {condition} {label} binaries (pst last MT):  {sum_of_products(post_cut * mask, last_events)}')


def print_common_envelope_cut_counts(phase, axis_cut, period_cut, inclination_cut, positive, negative, printer=print):
    """Print CE and non-CE counts for the supplied transfer-phase cuts."""
    conditions = (
        ('semimajor axis < 3.0 AU', axis_cut),
        ('orbital period < 70 days', period_cut),
        ('orbital inclination (COSI) <  np.cos(np.deg2rad(89.9))', inclination_cut),
    )
    for label, cut in conditions:
        printer(f'Number of systems with {label} AND undergoing CE ({phase} MT):  {sum_of_products(cut, positive)}')
        printer(f'Number of systems with {label} AND NOT undergoing CE ({phase} MT):  {sum_of_products(cut, negative)}')


def print_mass_transfer_phase_counts(phase, bh_ns, ns_bh, non_bh, axis_cut, period_cut, inclination_cut,
                                     positive, negative, printer=print):
    """Print the population and common-envelope counts for one transfer phase."""
    spacing = ' ' if phase == 'pre' else '  '
    printer(f'Number of BH-NS binaries ({phase} MT):{spacing}{np.sum(bh_ns)}')
    printer(f'Number of NS-BH binaries ({phase} MT):{spacing}{np.sum(ns_bh)}')
    printer(f'Number of systems without any BHs ({phase} MT):  {np.sum(non_bh)}')
    printer(f'Number of systems with semimajor axis < 3.0 AU ({phase} MT):  {np.sum(axis_cut)}')
    printer(f'Number of systems undergoing CE ({phase} MT):  {np.sum(positive)}')
    printer(f'Number of systems not undergoing CE ({phase} MT):  {np.sum(negative)}')
    print_common_envelope_cut_counts(phase, axis_cut, period_cut, inclination_cut, positive, negative, printer=printer)


def binary_stellar_type_masks(primary, secondary):
    """Return non-BH, BH-NS, NS-BH, BH-MS, and MS-BH masks."""
    return ((primary != 14) & (secondary != 14),
            (primary == 14) & (secondary == 13),
            (primary == 13) & (secondary == 14),
            (primary == 14) & ((secondary == 0) | (secondary == 1)),
            ((primary == 0) | (primary == 1)) & (secondary == 14))


def transfer_orbit_masks(pre_axis, post_axis, pre_period, post_period, *,
                         axis_limit_au=3.0, period_limit_days=70,
                         tight_axis_limit_au=0.4, tight_period_limit_days=30):
    """Return inclusive pre/post semimajor-axis [AU] and period [day] cuts."""
    return (pre_axis <= axis_limit_au, post_axis <= axis_limit_au,
            pre_period <= period_limit_days, post_period <= period_limit_days,
            pre_axis <= tight_axis_limit_au, post_axis <= tight_axis_limit_au,
            pre_period <= tight_period_limit_days, post_period <= tight_period_limit_days)


def concatenate_masked_pair(first, second, mask):
    """Multiply each input by the same mask and concatenate them in order."""
    return np.concatenate([first * mask, second * mask])


def main_sequence_companion_events(primary, secondary, event_mask):
    """Select events with either component's BH-MS mask set."""
    return (primary | secondary) & event_mask


def changed_component_events(primary, secondary):
    """Select events whose primary or secondary change flag equals one."""
    return (primary == 1) | (secondary == 1)


def orbital_period(m1, m2, semimajax):
    # G =  39.4769264 # gravitational constant in AU^3 / (year^2 x Msun) 
    # M = (np.asarray(m1) + np.asarray(m2))
    # A = np.asarray(semimajax)
    # orbitalPeriod = (np.sqrt((4 * np.pi**2 * A**3)) / np.sqrt(G * M)) * 365.25
    G = const.G # units of m^3 kg^-1 s^-2
    m1 = m1 * const.M_sun # units of kg
    m1 = m1.to(u.kg)
    m2 = m2 * const.M_sun # units of kg
    m2 = m2.to(u.kg)
    A = semimajax * u.au # units of m
    A = A.to(u.m)
    orbitalPeriod = _orbital_period_kernel(A, G * (m1 + m2), separate_square_roots=True) # units of s
    orbitalPeriod = orbitalPeriod.to(u.hour).value
    # print('max orbital period in hours:', np.max(orbitalPeriod))
    orbitalPeriod = orbitalPeriod / 24 # units of days
    # print('max orbital period in days:', np.max(orbitalPeriod))

    return orbitalPeriod

def orbital_inclination(r1,r2,semimajax):

    #both radius and semimajax are in solar radii, no need to convert
    R = np.maximum(np.asarray(r1),np.asarray(r2))
    #print(R)
    RoverA = R/np.asarray(semimajax)

    return RoverA

def periapsis(semimajax, eccentricity):
    return pericenter_distance(semimajax, eccentricity)

def searchability(orbital_inclination):

    inc = np.random.uniform(-np.pi,np.pi,len(orbital_inclination))
    cosi = np.absolute(np.cos(inc))
    print(cosi)
    searchability_index = cosi <= np.cos(np.deg2rad(89.9))

    return searchability_index

def envelope_ejection(r1,r2,postcesemimajax):
    R = np.asarray(r1) + np.asarray(r2)
    ejection = R < np.asarray(postcesemimajax)

    return ejection



def density(counts, bins):
    """
    Calculate the density of points in a histogram.
    
    Parameters:
    counts (array-like): The counts of points in each bin.
    bins (array-like): The edges of the bins.
    
    Returns:
    array: The density of points in each bin.
    """
    bin_widths = np.diff(bins)
    return counts / bin_widths

def kroupa_imf(masses):
    """
    Calculate the Kroupa IMF for a given array of masses.
    
    Parameters:
    masses (array-like): Array of masses in solar masses.
    
    Returns:
    array: Kroupa IMF values for the given masses.
    """
    return np.array([kroupa_imf_continuous(m) for m in masses])

def kroupa_imf_normalized(m_min, m_max):
    """
    Normalize the Kroupa IMF for a given array of masses.
    
    Parameters:
    masses (array-like): Array of masses in solar masses.

    Returns:
    array: Normalized Kroupa IMF values for the given masses.
    """

    masses = np.linspace(m_min, m_max, 1000)
    normalization = kroupa_imf_normalization(m_min, m_max)
    imf = kroupa_imf(masses)
    return imf / normalization

def mylog(x, y):
    """Return base-ten logarithms of finite positive pairs, preserving alignment."""
    first = np.ma.asarray(x)
    second = np.ma.asarray(y)
    if first.shape != second.shape:
        raise ValueError("Paired logarithm inputs must have the same shape")
    valid = (
        ~np.ma.getmaskarray(first)
        & ~np.ma.getmaskarray(second)
        & finite_pair_mask(first.data, second.data)
        & (first.data > 0)
        & (second.data > 0)
    )
    return np.log10(first.data[valid]), np.log10(second.data[valid])

def percentage(size, vals):
    return scaled_fraction(vals, size, scale=100)

def ppm(size, vals):
    return scaled_fraction(vals, size, scale=1e6)


def population_histogram2d(first, second, population_size, *, bins=20, scale=100, logarithmic=True):
    """Histogram paired values in log or linear space, scaled by population size."""
    if logarithmic:
        first, second = mylog(first, second)
    counts, first_edges, second_edges = np.histogram2d(first, second, bins=bins)
    return scaled_fraction(counts, population_size, scale=scale), first_edges, second_edges

# s = searchability(np.random.uniform(-1,1,10))

#print(np.shape(s))
#print(s)
# print(const.G)
# print(const.M_sun)
# print(u.M_sun)
# print(const.M_sun.to(u.kg))
# print(u.M_sun.to(u.kg))
# print((93*const.R_sun).to(u.au))
# G = const.G # units of m^3 kg^-1 s^-2
# m1 = (3*u.M_sun).to(u.kg) # units of kg
# m2 = (8*u.M_sun).to(u.kg)  # units of kg
# A = (7 * u.au).to(u.m) # units of m
# orbitalPeriod = (np.sqrt((4 * np.pi**2 * A**3)) / np.sqrt(G * (m1 + m2))) 
# print(orbitalPeriod)
# orbinc = orbital_inclination([1,2,3],[4,5,6],[70,80,90])
# print(orbinc)
# se = searchability(np.random.uniform(-1,1,1000000))
# print(np.sum(se))
# print('percentage of searchability:', np.sum(se)/len(se))
# print(np.arccos(2.228e-6))
# print(np.deg2rad(89.99))
# print(np.cos(np.deg2rad(89.99)))
