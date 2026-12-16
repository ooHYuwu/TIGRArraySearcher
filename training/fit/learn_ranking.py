import numpy as np
from scipy.linalg import solve


def fit(x,y,reg=30):
    mean=x.mean(0);sd=x.std(0);sd[sd<1e-8]=1.
    z=(x-mean)/sd;ym=y.mean();beta=solve(z.T@z+np.eye(z.shape[1])*reg,z.T@(y-ym),assume_a='pos')
    return dict(mean=mean.tolist(),sd=sd.tolist(),beta=beta.tolist(),intercept=float(ym))


def predict(x,fit):return (x-np.array(fit['mean']))/np.array(fit['sd'])@np.array(fit['beta'])+fit['intercept']
