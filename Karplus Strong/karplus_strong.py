import numpy as np
from scipy.io.wavfile import write
from random import random

def karplus_strong(waveform, number_samples):
	""" Renvoie un sons avec la méthode de karplus-strong
	d'extrait sonore "waveform"
	de période "len(waveform)"
	de longueur "number_samples" """
	
	output_samples = []
	
	for _ in range(number_samples // len(waveform)):
		# Applique le passe bas a "waveform"
		for i in range(len(waveform)):
			waveform[i] = (waveform[i] + waveform[(i-1)]) / 2 # Passe bas
		
		output_samples += waveform
	
	return np.array(output_samples)

def karplus_strong_with_noise(name, duration, frequency, sampling_rate = 44100):
	""" Écrit un sons avec la méthode de karplus-strong
	de nom de fichier "name"
	de fréquence "frequency"
	de durée "duration"
	de fréquence d'échantillonnage "sampling_rate" """
	
	noise_samples = [random() * 2 - 1 for _ in range(sampling_rate//frequency)]
	pluck_samples = karplus_strong(noise_samples, int(sampling_rate * duration))
	write(name, sampling_rate, pluck_samples)

karplus_strong_with_noise("output_file.wav", 2, 202)
