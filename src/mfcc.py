import librosa
import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.rcParams["pgf.texsystem"] = "pdflatex"


# Charger les fichiers audio
def load_audio(file_path):
    y, sr = librosa.load(file_path)
    return y, sr


# Extraire les MFCC
def extract_mfcc(y, sr, n_mfcc=13):
    mfccs = librosa.feature.mfcc(y=y, sr=sr, n_mfcc=n_mfcc)
    return mfccs


# Chemins vers les fichiers audio
file_synth = "../generated/si.wav"
file_real = "../generated/si_sample.wav"

# Charger les audios
y_synth, sr_synth = load_audio(file_synth)
y_real, sr_real = load_audio(file_real)
duree = len(y_synth) / sr_synth
print(f"duree: {duree}")

# Extraire les MFCC
mfcc_synth = extract_mfcc(y_synth, sr_synth)
mfcc_real = extract_mfcc(y_real, sr_real)

mfcc_synth_mean = np.mean(mfcc_synth, axis=1)
mfcc_real_mean = np.mean(mfcc_real, axis=1)

# Visualisation (optionnel)
plt.figure(figsize=(12, 6))
plt.subplot(2, 1, 1)
plt.title("Son généré")
plt.imshow(
    mfcc_synth,
    cmap="viridis",
    aspect="auto",
    origin="lower",
    extent=[0, duree, 0, mfcc_synth.shape[0]],  # [xmin, xmax, ymin, ymax]
)
plt.colorbar()

plt.subplot(2, 1, 2)
plt.title("Son enregistré")
plt.imshow(
    mfcc_real,
    cmap="viridis",
    aspect="auto",
    origin="lower",
    extent=[0, duree, 0, mfcc_synth.shape[0]],  # [xmin, xmax, ymin, ymax]
)
plt.colorbar()

plt.tight_layout()
plt.show()
