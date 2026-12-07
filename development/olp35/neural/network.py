"""Original Adrian Dunkley CNN/GRU fusion architecture recovered from v3_vet.py.
Source archive SHA-256: 75b333659775a8fd68fadf818273f67fad2c0a33d238463eb28a82087be324ed.
No historical checkpoint is loaded. New training and corrected features live in train_vetter.py.
"""
import numpy as np
import torch
import torch.nn as nn
N_IND=9
EMB=32
def spec_ind_channels():
    """Channel indices of each indicator slot in the spec view (three centres) and in the phase view."""
    spec = [[c * (2 + N_IND) + 2 + j for c in range(3)] for j in range(N_IND)]
    phase = [2 + j for j in range(N_IND)]
    return spec, phase


class SpecNet(nn.Module):
    def __init__(self, d=32):
        super().__init__()
        self.body = nn.Sequential(nn.Conv1d(34, 32, 5, padding=2), nn.ReLU(), nn.Conv1d(32, 32, 5, padding=2), nn.ReLU(),
                                  nn.MaxPool1d(2), nn.Conv1d(32, 48, 3, padding=1), nn.ReLU())
        self.out = nn.Sequential(nn.Linear(96, d), nn.ReLU())

    def forward(self, x):
        h = self.body(x)
        return self.out(torch.cat([h.mean(-1), h.amax(-1)], 1))


class PhaseNet(nn.Module):
    def __init__(self, d=16):
        super().__init__()
        self.body = nn.Sequential(nn.Conv1d(2 + N_IND, 24, 5, padding=2, padding_mode="circular"), nn.ReLU(),
                                  nn.Conv1d(24, 32, 5, padding=2, padding_mode="circular"), nn.ReLU())
        self.out = nn.Sequential(nn.Linear(64, d), nn.ReLU())

    def forward(self, x):
        h = self.body(x)
        return self.out(torch.cat([h.mean(-1), h.amax(-1)], 1))


class TrackNet(nn.Module):
    def __init__(self, d=16):
        super().__init__()
        self.gru = nn.GRU(6, 16, batch_first=True, bidirectional=True)
        self.out = nn.Sequential(nn.Linear(32, d), nn.ReLU())

    def forward(self, x):
        _, h = self.gru(x)
        return self.out(torch.cat([h[0], h[1]], 1))


class ScalNet(nn.Module):
    def __init__(self, n_in, d=16):
        super().__init__()
        self.out = nn.Sequential(nn.Linear(n_in, 48), nn.ReLU(), nn.Linear(48, d), nn.ReLU())

    def forward(self, x):
        return self.out(x)


class Fusion(nn.Module):
    def __init__(self, n_scal):
        super().__init__()
        self.spec, self.phase, self.track, self.scal = SpecNet(), PhaseNet(), TrackNet(), ScalNet(n_scal)
        self.heads = nn.ModuleList([nn.Linear(32, 1), nn.Linear(16, 1), nn.Linear(16, 1), nn.Linear(16, 1)])
        self.drop = nn.Dropout(0.2)
        self.fuse = nn.Sequential(nn.Linear(80, EMB), nn.ReLU())
        self.final = nn.Linear(EMB, 1)

    def forward(self, spec, phase, track, scal):
        parts = [self.spec(spec), self.phase(phase), self.track(track), self.scal(scal)]
        branch = [h(self.drop(p)).squeeze(1) for h, p in zip(self.heads, parts)]
        emb = self.fuse(self.drop(torch.cat(parts, 1)))
        return self.final(emb).squeeze(1), branch, emb


def transform(spec, phase, track, scal, mu, sd):
    """Fixed input scaling (no learned parts)."""
    return (np.log1p(np.clip(spec, 0, 20)).astype(np.float32), (np.clip(phase, -10, 10) / 3.0).astype(np.float32),
            np.clip(track, -10, 10).astype(np.float32), ((scal - mu) / sd).astype(np.float32))


def augment(spec, phase, track, rng):
    """Symmetries the physics allows: mirror of the local frequency axis, time reversal, missing indicators."""
    spec, phase, track = spec.copy(), phase.copy(), track.copy()
    n = len(spec)
    m = rng.uniform(size=n) < 0.5
    spec[m] = spec[m][:, :, ::-1]
    m = np.where(rng.uniform(size=n) < 0.5)[0]
    phase[m] = phase[m][:, :, ::-1]
    for i in m:
        k = int(track[i, :, 5].sum())
        track[i, :k] = track[i, :k][::-1]
        track[i, :k, 1] *= -1
        track[i, :k, 4] = 1 - track[i, :k, 4]
    sc, pc = spec_ind_channels()
    for i in np.where(rng.uniform(size=n) < 0.3)[0]:
        for j in np.where(rng.uniform(size=N_IND) < 0.3)[0]:
            spec[i, sc[j]] = 0
            phase[i, pc[j]] = 0
    return spec, phase, track


