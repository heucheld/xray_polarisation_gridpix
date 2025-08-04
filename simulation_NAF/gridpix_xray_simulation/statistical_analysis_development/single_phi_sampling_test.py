import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.optimize import curve_fit
from scipy.stats import norm

#----- Input -----#
plot_density = False
sampling_p_pol = True
events = 1000
np.random.seed(42)
if sampling_p_pol:
    initial_guess = [1 / (2 * np.pi), 0, 0] #Fitting range cos^2 for stat. evaluation of phase determination
else:
    initial_guess = [1 / (2 * np.pi), 0, np.pi/2] #Fitting range cos^2 for stat. evaluation of phase determination
alpha_1sigma = 0.32 # confidence level (0.32: 68% confidence interval)
alpha_2sigma = 0.05 # confidence level (0.05: 95% confidence interval)
alpha_3sigma = 0.003 # confidence level (0.003: 99.7% confidence interval)
#----- Input -----#



#----- Functions -----#

#### p-polarisation ####
# PDF of cos^2 distribution over [-pi, pi]
def pdf_cos2(x):
    return (np.cos(x) ** 2) * (1 / (2 * np.pi))

# CDF of cos^2 distribution over [-pi, pi]
def cdf_cos2(x):
    return (x + np.sin(2 * x) / 2 + np.pi) / (2 * np.pi)


#### s-polarisation ####
# PDF of shifted cos^2 distribution over [-pi, pi]
def pdf_cos2_shifted(x):
    return (np.cos(x + np.pi / 2) ** 2) * (1 / (2 * np.pi))

# CDF of shifted cos^2 distribution over [-pi, pi]
def cdf_cos2_shifted(x):
    return (x - np.sin(2 * x) / 2 + np.pi) / (2 * np.pi)

# Define the cos^2 function to fit
def cos2_fit(x, amplitude, offset, phase):
    return amplitude * np.cos(x+phase) ** 2 + offset



#----- Functions -----#


# Generate x values, corresponding CDF values and inverse CDF function
x_vals = np.linspace(-np.pi, np.pi, 1000)
if sampling_p_pol == True:
    cdf_vals = cdf_cos2(x_vals)
else:
    cdf_vals = cdf_cos2_shifted(x_vals)
inverse_cdf = interp1d(cdf_vals, x_vals, bounds_error=False, fill_value="extrapolate")

# Generate uniform random values between 0 and 1 for chosen number of events and finally samples using the inverse CDF
uniform_random_values = np.random.rand(events)
samples = inverse_cdf(uniform_random_values)

# Create histogram data, fit cos^2 function and extract paramters
hist, bin_edges = np.histogram(samples, bins=50, density=plot_density)
bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
bounds = ([0, -np.inf, -np.pi/4], [np.inf, np.inf, 3/4 * np.pi])  # Restrict phase to [- pi/4, 3/4pi] to force phase for p-polarisation to converge at 0 and for s-polarisation to pi/2 instead of multiples of pi.
popt, pcov = curve_fit(cos2_fit, bin_centers, hist, p0=initial_guess, bounds=bounds)
amplitude_opt, offset_opt, phase_opt = popt

# Statistical calculations
fitted_values = cos2_fit(bin_centers, *popt)
residuals = hist - fitted_values
# --> Coefficient of determination (R^2)
ss_res = np.sum(residuals**2)
ss_tot = np.sum((hist - np.mean(hist))**2)
r_squared = 1 - (ss_res / ss_tot)
# --> Calculate chi-squared
chi_squared = np.sum((residuals**2) / fitted_values)
# --> DOF
dof = len(bin_centers) - len(popt)
# --> Standard error of the parameters
perr = np.sqrt(np.diag(pcov))
# confidence interval calculation for the phase parameter
z_val_1sigma = norm.ppf(1 - alpha_1sigma / 2)
z_val_2sigma = norm.ppf(1 - alpha_2sigma / 2)
z_val_3sigma = norm.ppf(1 - alpha_3sigma / 2)

ci_phase_1sigma = (phase_opt - z_val_1sigma * perr[2], phase_opt + z_val_1sigma * perr[2])
ci_phase_2sigma = (phase_opt - z_val_2sigma * perr[2], phase_opt + z_val_2sigma * perr[2])
ci_phase_3sigma = (phase_opt - z_val_3sigma * perr[2], phase_opt + z_val_3sigma * perr[2])

# Print the quality metrics
print(f"Optimal parameters: amplitude = {amplitude_opt}, offset = {offset_opt}, phase = {phase_opt}")
print(f"R^2: {r_squared}")
print(f"Chi-squared/ndf: {chi_squared}/{dof}")
print(f"Standard error of phase: {perr[2]}")
print(f"68% confidence interval for phase: {ci_phase_1sigma}")
print(f"95% confidence interval for phase: {ci_phase_2sigma}")
print(f"99.7% confidence interval for phase: {ci_phase_3sigma}")


# Plot histogram of the samples and the fitted cos^2 function
plt.hist(samples, bins=50, density=plot_density, alpha=0.8, color='black', label='Sampled Data')
x_plot = np.linspace(-np.pi, np.pi, 1000)
plt.plot(x_plot, cos2_fit(x_plot, amplitude_opt, offset_opt, phase_opt), 'b-', lw=2, label='Fitted cos^2')

if plot_density == True:
    ylabel = 'Density'
    # Plot the theoretical PDF
    # x_plot = np.linspace(-np.pi, np.pi, 1000)
    # plt.plot(x_plot, pdf_cos2(x_plot), 'r-', lw=2, label='Theoretical PDF')
else:
    ylabel = 'Entries'

plt.xlabel(r'$\phi$ [rad]')
plt.ylabel(ylabel)
if sampling_p_pol == True:
    plt.title(r'Sampling from $\cos^2(\phi)$, p-polarisation')
else:
    plt.title(r'Sampling from $\cos^2(\phi + \pi/2)$, s-polarisation')
plt.legend()
plt.show()
