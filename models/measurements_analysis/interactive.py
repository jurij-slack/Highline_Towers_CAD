import numpy as np
import matplotlib.pyplot as plt

from matplotlib.widgets import Slider, Button
from scipy.fft import rfft, rfftfreq


def analysis(
    file,
    timewindow=20,     # initial window length [s]
    shift=4,           # initial window start [min]
    samplerate=40,     # sampling rate [Hz]
):
    data = np.genfromtxt(file, skip_header=16)

    # If the CSV has several columns, select the desired one:
    # data = data[:, 1]

    total_time_seconds = data.size / samplerate
    total_time_minutes = total_time_seconds / 60

    time = np.arange(data.size) / (60 * samplerate)

    # Leave space at the bottom for the sliders.
    fig, ax = plt.subplots(2, figsize=(14, 12))
    fig.subplots_adjust(bottom=0.20, hspace=0.3)

    # Initial plots
    full_line, = ax[0].plot(
        time,
        data,
        lw=0.5,
        color="tab:blue",
        label="Complete signal",
    )

    window_line, = ax[0].plot(
        [],
        [],
        lw=1.0,
        color="red",
        label="FFT window",
    )

    fft_line, = ax[1].plot([], [], lw=0.8)

    ax[0].set_xlabel("Time in min")
    ax[0].set_ylabel("Signal in kN")
    ax[0].legend()

    ax[1].set_xlabel("Frequency [Hz]")
    ax[1].set_ylabel("Amplitude")
    ax[1].set_xlim(0.0, 4.0)
    ax[1].grid(alpha=0.25)

    # Slider axes
    shift_slider_ax = fig.add_axes([0.15, 0.10, 0.70, 0.025])
    window_slider_ax = fig.add_axes([0.15, 0.055, 0.70, 0.025])
    save_button_ax = fig.add_axes([0.87, 0.075, 0.08, 0.04])

    shift_slider = Slider(
        ax=shift_slider_ax,
        label="Start in min",
        valmin=0.0,
        valmax=total_time_minutes,
        valinit=min(shift, total_time_minutes),
        valstep=1 / (60 * samplerate),  # one sample
    )

    window_slider = Slider(
        ax=window_slider_ax,
        label="Window in s",
        valmin=1.0,
        valmax=min(120.0, total_time_seconds),
        valinit=min(timewindow, total_time_seconds),
        valstep=1 / samplerate,
    )

    save_button = Button(save_button_ax, "Save")

    def update(_=None):
        """Update the selected interval and its FFT."""
        start_seconds = shift_slider.val * 60
        window_seconds = window_slider.val

        start_index = int(round(start_seconds * samplerate))
        window_samples = int(round(window_seconds * samplerate))

        # Prevent the selected window from extending past the data.
        stop_index = min(start_index + window_samples, data.size)

        if stop_index - start_index < 2:
            return

        data_window = data[start_index:stop_index]
        time_window = time[start_index:stop_index]

        n_samples = data_window.size

        frequencies = rfftfreq(n_samples, d = 1 / samplerate)
        amplitudes = np.abs(rfft(data_window)) / n_samples

        window_line.set_data(time_window, data_window)

        # Exclude the zero-frequency/DC component.
        fft_line.set_data(frequencies[1:], amplitudes[1:])

        # Automatically adjust the FFT amplitude axis.
        visible = frequencies <= ax[1].get_xlim()[1]
        visible_amplitudes = amplitudes[visible]

        if visible_amplitudes.size > 1:
            ymax = visible_amplitudes[1:].max()
            ax[1].set_ylim(0, ymax * 1.1 if ymax > 0 else 1)

        start_min = start_index / (60 * samplerate)
        actual_window_seconds = n_samples / samplerate

        ax[0].set_title(
            f"Window start: {start_min:.3f} min | "
            f"Window length: {actual_window_seconds:.2f} s"
        )

        fig.canvas.draw_idle()

    def save_figure(_):
        output = (
            "/home/jurij/Projects/highline_towers_cl/"
            "B5_abspannung/plots.pdf"
        )
        fig.savefig(output, bbox_inches="tight")
        print(f"Saved figure to: {output}")

    shift_slider.on_changed(update)
    window_slider.on_changed(update)
    save_button.on_clicked(save_figure)

    update()
    plt.show()


def main():
    file_0 = "/home/jurij/Projects/highline_towers_cl/B2_abspannung/dyneema_45deg.csv"
    file_1 = '/home/jurij/Projects/highline_towers_cl/B3_abspannung/carbon_5deg.csv'
    file_2 = '/home/jurij/Projects/highline_towers_cl/B4_abspannung/carbon_15deg.csv'
    file_3 = '/home/jurij/Projects/highline_towers_cl/B5_abspannung/dyneema_45deg.csv'
    file_4 = '/home/jurij/Projects/highline_towers_cl/B6_abspannung/half_marathon_45deg.csv'

    analysis(
        file_3,
        timewindow=20,
        shift=4,
        samplerate=40,
        
    )


if __name__ == "__main__":
    main()

