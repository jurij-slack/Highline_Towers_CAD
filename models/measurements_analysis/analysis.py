import numpy as np
import matplotlib.pyplot as plt

from scipy.fft import rfft, rfftfreq


def analysis(
    file, 
    timewindow = 20,   # s
    samplerate = 40,   # Hz
    shift = 4,         # min
):
    
    fftwindow = timewindow * samplerate
    shift *= 60 * samplerate     # minutes x seconds x Hz

    data = np.genfromtxt(file, skip_header=16)

    data_window = data[shift:shift+fftwindow]

    N = data_window.shape[0] # number of samples

    f = rfftfreq(N, 1/samplerate)
    aX = abs(rfft(data_window)/N)


    time = np.arange(data.shape[0])/(60*40)
    
    fig, ax = plt.subplots(2, figsize=(14,14))


    ax[0].plot(time, data, lw = 0.5)
    ax[0].plot(
        time[shift:shift+fftwindow], 
        data_window, 
        lw = 0.5, 
        color='red'
    )
    print(aX)
    ax[1].plot(f[1:], aX[1:], lw=0.5)
    # ax[1].set_ylim(-0.002, 0.05)
    ax[1].set_xlim(0.0, 4.0)

    fig.savefig('/home/jurij/Projects/highline_towers_cl/B2_abspannung/plots.pdf')
    plt.show()



def main():
    file_0 = '/home/jurij/Projects/highline_towers_cl/B2_abspannung/dyneema_45deg.csv'
    file_1 = '/home/jurij/Projects/highline_towers_cl/B3_abspannung/carbon_5deg.csv'

    # files = [file_0, file_1] Placeholder for later multidisplay

    analysis(file_0)



if __name__ == '__main__':
    main()



