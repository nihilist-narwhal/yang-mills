"""Full observation path for a trace-tilted SU(2) rotor."""
import numpy as np
from scipy.linalg import eigvalsh
from check_orbit import grid


def model(beta,mag,n):
    th = np.pi*np.arange(1,n+1)/(n+1)
    x,s = np.cos(th),np.sin(th)
    M = np.exp(mag*(x-1)/2)
    T = M[:,None]*M*np.exp(beta*(np.cos(th[:,None]-th)-1))
    T *= -np.expm1(-2*beta*s[:,None]*s)
    psi = M*s
    for _ in range(1200):
        tmp = T@psi
        tmp /= np.linalg.norm(tmp)
        if np.linalg.norm(tmp-psi)<1e-14:
            break
        psi = tmp
    assert np.linalg.norm(T@psi/(psi@T@psi)-psi)<1e-12
    return x,s,M,psi,T/(psi@T@psi)


def rates(beta,t,params,nz,na):
    x,s,M,psi,T = params
    u,du = grid(-1,1,na)
    u = u[:,None,None]
    q,wq = grid(-4*np.sqrt(t)-9,9,nz)
    radii,wr = grid(0,2*np.sqrt(t)+9,nz)
    left = s*M*psi*np.exp((2*t+np.sqrt(t)*q[:,None])*(x-1))
    rem = beta-t
    pref = np.exp(rem*(x[:,None]*x-1))
    base = rem*s[:,None]
    rows = []
    for r,w in zip(radii,wr):
        rho = r*np.sqrt(t)
        length = np.sqrt(rho**2+base**2+2*rho*base*u)
        a = s*length
        # Average Y's axis analytically conditional on the X axis.
        D = (du[:,None,None]/2)*np.exp(rho*u*s[:,None]+a)*(-np.expm1(-2*a))/(2*a)
        L = 1/np.tanh(a)-1/a
        grad = s[:,None]*u+s*L*(rho+base*u)/length
        B = D.sum(axis=0)*pref
        F = (D*grad).sum(axis=0)*pref
        weight = left*(left@B.T)
        norm = weight.sum(axis=1)
        p = weight/norm[:,None]
        # Conditional means of S parallel to the two observation axes.
        first = x+((left*x)@B.T)/(left@B.T)
        second = (left@F.T)/(left@B.T)
        first -= (first*p).sum(axis=1)[:,None]
        second -= (second*p).sum(axis=1)[:,None]
        mass = wq*w*r*r*np.exp(-(q*q+r*r)/2)*norm
        rows.append((mass,p,first,second))
    prob,p,d,e = [np.concatenate(block) for block in zip(*rows)]
    prob /= prob.sum()
    post = p/psi
    prior_error = np.linalg.norm(prob@post-psi)
    a,b,c = [(p*v).sum(axis=1) for v in (d*d,e*e,d*e)]
    chi = (a+b+np.hypot(a-b,2*c))/2
    # Matrices on L2(prior) in orthonormal coordinates. Remove constants.
    def gram(A,w):
        return (A.T*w)@A
    K = gram(post,prob)
    derivative = gram(post*d,prob)+gram(post*e,prob)
    R = np.eye(len(x))-K+np.outer(psi,psi)
    top = eigvalsh(derivative,R)[-1]
    f = (x-psi**2@x)*psi
    variance = f@R@f
    actual = f@derivative@f/variance
    projected = (prob*chi)@((p*(x-(p@x)[:,None])**2).sum(axis=1))/variance
    return np.array([actual,projected,top]),prior_error,K,derivative


def integrate(beta,mag,orders):
    n,nz,na,nt = orders
    par = model(beta,mag,n)
    x,s,M,psi,T = par
    f = (x-psi**2@x)*psi
    true = -np.log1p(-f@T@f/(f@f))
    optimum = -np.log1p(-eigvalsh(T)[-2])
    h,w = grid(0,np.log1p(beta),nt)
    total = np.zeros(3)
    error = 0.
    summed = np.outer(psi,psi)
    for t,weight in zip(np.expm1(h),w*np.exp(h)):
        rate,err,_,dK = rates(beta,t,par,nz,na)
        total += weight*rate
        summed += weight*dK
        error = max(error,err)
    _,prior,at_end,_ = rates(beta,beta,par,nz,na)
    errs = (max(prior,error),np.linalg.norm(at_end-T),np.linalg.norm(summed-T))
    return np.array([true,*total, optimum]),errs


def profile(beta,mag):
    params = model(beta,mag,36)
    for s in (1/1024,1/128,1/32,1/16,1/8,1/4,1/2,1):
        v,err,K,_ = rates(beta,beta*s,params,100,36)
        assert err<1e-8
        print(beta,mag,s,*[f'{x:.8f}' for x in v*beta*s],
              f'{-np.log1p(-eigvalsh(K)[-2]):.8f}')


def controls():
    from scipy.integrate import quad
    for beta in (4,16,64):
        # A binary prior. Law of the endpoint observation is tilted
        # by cosh(z)^2, cancelling one power of posterior variance.
        peak = np.sqrt(beta/(2*np.pi))*quad(
            lambda z: np.exp(-z*z/(2*beta))/np.cosh(z)**2,-40,40)[0]
        assert peak>1
        print('binary beta, final log-scale rate',beta,peak)
    for omega in (1.,1e-2,1e-4):
        a = 1e-4
        r = np.exp(-a*omega)
        def k(s):
            return s*r*(1+r)/(-np.expm1(-a*omega)+2*s*r)
        def scaled(s):
            hazard = r*(1+r)/((-np.expm1(-a*omega)+2*s*r)*(1+s*r))
            return s*2*k(s)/(1+k(s))*hazard
        assert max(scaled(np.geomspace(a,1,501)))<=1
        print('Gaussian omega, early cost',omega,-np.log1p(-k(a)**2))


if __name__=='__main__':
    print('beta field  trace-exact  trace-integral  projected  adaptive  optimal  max-error')
    for beta,mag in [(8,8),(16,0),(16,.0625),(16,.25),(16,1),(16,4),(16,16)]:
        low,err1 = integrate(beta,mag,(32,76,32,26))
        v,err = integrate(beta,mag,(36,100,36,32))
        discrepancy = max(max(err),max(abs(v-low)),abs(v[0]-v[1]))
        print(beta,mag,*[f'{x:.9f}' for x in v],f'{discrepancy:.2e}',flush=True)
        assert discrepancy < 4e-7
        assert v[1]<=min(v[2],v[3])+2e-7 and v[4]<=v[3]+2e-7
    print('beta field precision  trace  projected  adaptive (rates per log precision)  fixed-input cost to date')
    for field in (0,.25,16):
        profile(16,field)
    controls()
