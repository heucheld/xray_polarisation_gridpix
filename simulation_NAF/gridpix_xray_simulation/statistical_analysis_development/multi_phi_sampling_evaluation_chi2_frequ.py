import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from scipy.optimize import curve_fit
from scipy.stats import norm
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MaxNLocator

#----- Input -----#
np.random.seed(42)
alpha_1sigma = 0.32 # confidence level (0.32: 68% confidence interval)
alpha_2sigma = 0.05 # confidence level (0.05: 95% confidence interval)
alpha_3sigma = 0.003 # confidence level (0.003: 99.7% confidence interval)

plot_density = False
sampling_p_pol = False

sample_min = 1
sample_max = 100
sample_steps = 1
number_bins = 100

limit_R2 = 0.3
limit_chi2overndf = 1
limit_phase = [-np.pi/30, np.pi/30]
limit_3s_CI = np.pi/8


if sampling_p_pol:
    initial_guess = [1 / (2 * np.pi), 0, 0] #Fitting range cos^2 for stat. evaluation of phase determination
else:
    initial_guess = [1 / (2 * np.pi), 0, np.pi/2] #Fitting range cos^2 for stat. evaluation of phase determination


bounds = ([0, 0, -np.inf], [np.inf, np.inf, np.inf])

plot_title = 'Quality Metrics and Confidence Interval vs. Sample Size for s-Polarisation'

output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/statistical_analysis_development/phi_sampling_evaluation/'
polarisation_string = "s-polarisation"
conditions = 'phase_bounds_pm_inf'
output_name = polarisation_string+'_cos2_fit_quality_metrics_phase_ci_sampling_'+str(sample_min)+'_'+str(sample_max)+'_'+str(sample_steps)+'_bins_'+str(number_bins)+'_'+conditions
histogram_directory = output_path+output_name+'/'
os.makedirs(histogram_directory, exist_ok=True)


#----- /Input -----#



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


#----- /Functions -----#


# Generate x values, corresponding CDF values and inverse CDF function
x_vals = np.linspace(-np.pi, np.pi, 1000)
if sampling_p_pol == True:
    cdf_vals = cdf_cos2(x_vals)
else:
    cdf_vals = cdf_cos2_shifted(x_vals)
inverse_cdf = interp1d(cdf_vals, x_vals, bounds_error=False, fill_value="extrapolate")


# Lists to store results
r_squared_values = []
chi_squared_values = []
dof_values = []
ci_lower_1sigma_values = []
ci_upper_1sigma_values = []
ci_lower_2sigma_values = []
ci_upper_2sigma_values = []
ci_lower_3sigma_values = []
ci_upper_3sigma_values = []
phase_estimates = []

sample_sizes = range(sample_min, sample_max+1, sample_steps) # List of sample sizes

# Loop over different sample sizes
for n_samples in sample_sizes:

    # Generate uniform random values between 0 and 1 for chosen number of events and finally samples using the inverse CDF
    uniform_random_values = np.random.rand(n_samples)
    samples = inverse_cdf(uniform_random_values)

    # Create histogram data, fit cos^2 function and extract paramters
    hist, bin_edges = np.histogram(samples, bins=number_bins, density=plot_density)
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

    try:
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

        # Store the results
        r_squared_values.append(r_squared)
        chi_squared_values.append(chi_squared)
        dof_values.append(dof)
        ci_lower_1sigma_values.append(ci_phase_1sigma[0])
        ci_upper_1sigma_values.append(ci_phase_1sigma[1])
        ci_lower_2sigma_values.append(ci_phase_2sigma[0])
        ci_upper_2sigma_values.append(ci_phase_2sigma[1])
        ci_lower_3sigma_values.append(ci_phase_3sigma[0])
        ci_upper_3sigma_values.append(ci_phase_3sigma[1])
        phase_estimates.append(phase_opt)

        # Plot the histogram and the fit
        plt.figure(figsize=(10, 6))
        plt.hist(samples, bins=number_bins, density=plot_density, alpha=0.6, label='Histogram')
        plt.plot(bin_centers, fitted_values, 'r-', label=f'Fit: $R^2$={r_squared:.2f}, $\chi^2$={chi_squared:.2f} (dof={dof}), phase={phase_opt:.2f} rad')
        plt.xlabel(r'$\phi$ [rad]')
        plt.ylabel('Entries')
        plt.title(f'Histogram and $cos^2$ Fit for Sample Size {n_samples}')
        plt.legend()
        plt.grid(True)

        # Save the plot
        plt.savefig(os.path.join(histogram_directory, f'histogram_fit_{n_samples}.png'), dpi=100)
        plt.close()

    except:
        r_squared_values.append(np.nan)
        chi_squared_values.append(np.nan)
        dof_values.append(np.nan)
        ci_lower_1sigma_values.append(np.nan)
        ci_upper_1sigma_values.append(np.nan)
        ci_lower_2sigma_values.append(np.nan)
        ci_upper_2sigma_values.append(np.nan)
        ci_lower_3sigma_values.append(np.nan)
        ci_upper_3sigma_values.append(np.nan)
        phase_estimates.append(np.nan)


# Polarisation Determination Value
determination_sample_size = 0

for i in range(len(phase_estimates)):
    if sampling_p_pol:
        if r_squared_values[i] > limit_R2 and (chi_squared_values[i]/dof_values[i]) < limit_chi2overndf and limit_phase[0] < phase_estimates[i] < limit_phase[1] and (ci_upper_3sigma_values[i]-ci_lower_3sigma_values[i]) < limit_3s_CI:
            determination_sample_size = sample_sizes[i]
            print(f'Determined p-Polarisation for {determination_sample_size} Photons.')
            break

    else:
        if r_squared_values[i] > limit_R2 and (chi_squared_values[i]/dof_values[i]) < limit_chi2overndf and (limit_phase[0]+np.pi/2) < phase_estimates[i] < (limit_phase[1]+np.pi/2) and (ci_upper_3sigma_values[i]-ci_lower_3sigma_values[i]) < limit_3s_CI:
            determination_sample_size = sample_sizes[i]
            print(f'Determined s-Polarisation for {determination_sample_size} Photons.')
            break

if determination_sample_size == 0:
    print('Determination of Polarisation Failed! More Photons needed!')

# Plotting the fit quality metrics and phase statistical evaluation results
fig = plt.figure(figsize=(10, 8))
gs = gridspec.GridSpec(3, 1, height_ratios=[1, 1, 2])  # Adjust height ratios as needed

# Plot R^2
ax0 = plt.subplot(gs[0])
ax0.plot(sample_sizes, r_squared_values, label='$R^2$', color='blue')
ax0.set_ylabel('$R^2$')
ax0.set_xticklabels([])
ax0.axvline(determination_sample_size, color='magenta', linestyle='--', linewidth=1)
ax0.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
ax0.set_title(plot_title)
ax0.legend()
ax0.grid(True)

# Plot Chi-squared
ax1 = plt.subplot(gs[1])
ax1.plot(sample_sizes, chi_squared_values, label='$\chi^2$ (dof='+str(dof)+')', color='red')
ax1.set_ylabel('$\chi^2$')
ax1.set_xticklabels([])
ax1.axvline(determination_sample_size, color='magenta', linestyle='--', linewidth=1)
ax1.set_ylim(0,500)
ax1.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
ax1.legend()
ax1.grid(True)

# Plot Phase from Fit and Confidence Intervals
ax2 = plt.subplot(gs[2])
ax2.plot(sample_sizes, phase_estimates, label='Phase ($cos^2$ fit)', color='black', alpha=1.0, zorder=4)
ax2.plot(sample_sizes, ci_lower_1sigma_values, color='yellow')
ax2.plot(sample_sizes, ci_upper_1sigma_values, color='yellow')
ax2.fill_between(sample_sizes, ci_lower_1sigma_values, ci_upper_1sigma_values, color='yellow', alpha=1.0, label='1-$\sigma$ CI', zorder=3)
ax2.plot(sample_sizes, ci_lower_2sigma_values, color='orange')
ax2.plot(sample_sizes, ci_upper_2sigma_values, color='orange')
ax2.fill_between(sample_sizes, ci_lower_2sigma_values, ci_upper_2sigma_values, color='orange', alpha=1.0, label='2-$\sigma$ CI', zorder=2)
ax2.plot(sample_sizes, ci_lower_3sigma_values, color='green')
ax2.plot(sample_sizes, ci_upper_3sigma_values, color='green')
ax2.fill_between(sample_sizes, ci_lower_3sigma_values, ci_upper_3sigma_values, color='green', alpha=1.0, label='3-$\sigma$ CI', zorder=1)
ax2.set_xlabel('Sample Size')
ax2.set_ylabel('Phase [rad]')
ax2.axvline(determination_sample_size, color='magenta', linestyle='--', linewidth=1)
if sampling_p_pol:
    ax2.set_ylim(-1,1)
else:
    ax2.set_ylim(0.5,2.5)
ax2.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
ax2.legend()
ax2.grid(True)

plt.savefig(output_path+output_name+'.png', dpi=300)
plt.show()
