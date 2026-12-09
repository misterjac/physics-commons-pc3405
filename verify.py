"""Reproduce the record-only QND feedback and compare marginal and complete KL."""
from math import sqrt
from statistics import NormalDist
import numpy as np


THETA = np.array([[0.,0.], [1.1,-.4], [1.5,.7]])
ALTERNATIVE = np.array([[0.,0.], [1.35,-.1], [1.1,.85]])
PRIOR = np.array([.20,.35,.45])
D, CHANNELS = THETA.shape


def posterior_logs(model, record_sums, durations):
    logp = np.zeros((len(durations), D))
    for b in range(D):
        response = model[(b+np.arange(D)) % D]
        logp[:,b] = (record_sums*response).sum(axis=(1,2))
        logp[:,b] -= 0.5*(durations*(response**2).sum(axis=1)).sum(axis=1)
    return logp


def log_record(logp):
    return np.logaddexp.reduce(logp + np.log(PRIOR), axis=1)


def matrix_audit():
    rng = np.random.default_rng(42)
    amp = rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
    rho = amp@amp.conj().T
    rho /= np.trace(rho)
    rho0 = rho.copy()
    sums = np.zeros((1,D,CHANNELS))
    durations = np.zeros((1,D))
    previous = 0
    for u in [2,0,1,1,2,0,1]:
        y = rng.normal(size=CHANNELS)
        sums[0,u] += y
        durations[0,u] += 1
        v = np.exp(.5*(THETA@y-.5*(THETA**2).sum(axis=1)))
        rho = np.roll(rho,(u-previous,u-previous),axis=(0,1))
        rho = v[:,None]*rho*v[None,:]
        rho /= rho.trace()
        logs = posterior_logs(THETA,sums,durations)[0]
        weights = np.exp(.5*(logs-max(logs)))
        direct = weights[:,None]*rho0*weights[None,:]
        direct = np.roll(direct/direct.trace(),(u,u),axis=(0,1))
        assert np.allclose(direct,rho) and np.linalg.eigvalsh(rho).min()>-1e-13
        previous = u
    print("Seven direct measurement and permutation updates agree with the compressed complex density filter.")


def experiment():
    rng = np.random.default_rng(3405)
    paths = 1024
    ids = np.arange(paths)
    latent = rng.choice(D,paths,p=PRIOR)
    guessed = np.zeros(paths,dtype=int)
    pilot = np.ones(paths,dtype=bool)
    pilots = np.zeros(paths,dtype=int)
    calibration = np.zeros((paths,D,CHANNELS))
    sums = np.zeros_like(calibration)
    durations = np.zeros((paths,D))
    pilot_expectation = 0.
    for epoch in range(1,2049):
        pilot_expectation += epoch**(-.5)
        for s in range(D):
            u = np.where(pilot,s,-guessed) % D
            actual = (latent+u) % D
            # Generate both half increments during the first unit hold.
            if s==0:
                first = .5*THETA[actual] + rng.normal(size=(paths,CHANNELS))/sqrt(2)
                second = .5*THETA[actual] + rng.normal(size=(paths,CHANNELS))/sqrt(2)
                y = first+second
                bridge = first[:,0]-second[:,0]
            else:
                y = THETA[actual]+rng.normal(size=(paths,CHANNELS))
            sums[ids,u] += y
            durations[ids,u] += 1
            calibration[pilot,s] += y[pilot]
        pilots += pilot
        dark_slot = np.argmin(calibration[:,:,0],axis=1)
        guessed = (-dark_slot) % D
        if epoch in (32,128,512,2048):
            fitted = calibration[ids[:,None],(np.arange(D)[None,:]-guessed[:,None])%D]/pilots[:,None,None]
            fitted[:,0] = 0
            fitted[:,1:,0] = np.clip(fitted[:,1:,0],.6,2.)
            fitted[:,1:,1] = np.clip(fitted[:,1:,1],-1.,1.)
            rmse = np.sqrt(np.mean(np.sum((fitted-THETA)**2,axis=(1,2))))
            ll = posterior_logs(THETA,sums,durations)
            alt = posterior_logs(ALTERNATIVE,sums,durations)
            joint = (ll-alt)[ids,latent]
            marginal = log_record(ll)-log_record(alt)
            bright = durations.sum(axis=1)-durations[ids,(-latent)%D]
            print(f"K={epoch:4d}: pilots {pilots.mean():6.2f}, bright fraction {bright.mean()/(D*epoch):.4f}, parameter RMSE {rmse:.4f}, mean record KL {marginal.mean():.3f}")
            assert abs(pilots.mean()-pilot_expectation) < .10*pilot_expectation
            if epoch==2048:
                cost = .5*pilot_expectation*np.sum((THETA-ALTERNATIVE)**2)
                assert (guessed==latent).all() and rmse < .26
                assert abs(marginal.mean()-cost) < .15*cost
                assert np.max(abs(marginal-joint))<1e-7
                print(f"Pilot KL term {cost:.3f}; observed and labelled record log ratios agree to <1e-7 on every final path.")
        pilot = bridge < NormalDist().inv_cdf((epoch+1)**(-.5))


if __name__ == "__main__":
    matrix_audit()
    experiment()
