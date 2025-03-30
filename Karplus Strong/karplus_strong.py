from numpy import array as np_array
from scipy.io.wavfile import write
from random import random

def karplus_strong(waveform, number_samples):
	""" Renvoie un sons avec la methode de karplus-strong
	d'extrait sonore "waveform"
	de periode "len(waveform)"
	de longueur "number_samples" """
	
	output_samples = []
	
	for wavetable_iteration in range(number_samples // len(waveform)):
		# Applique le passe bas a "waveform"
		for i in range(len(waveform)):
			# Simple passe bas
			waveform[i] = (waveform[i] + waveform[(i-1)]) / 2
		
		output_samples += waveform
	
	return np_array(output_samples)

def karplus_strong_with_noise(name, duration, frequency):
	""" Ecrit un sons avec la methode de karplus-strong
	de nom de fichier "name"
	de frequence "frequency"
	de duree "duration" """
	sampling_rate = 44000
	
	noise_samples = [random() * 2 - 1 for i in range(sampling_rate/frequency)]
	pluck_samples = karplus_strong(noise_samples, int(sampling_rate * duration))
	write(name, sampling_rate, pluck_samples)

karplus_strong_with_noise("output_file.wav", 1.5, 303)
