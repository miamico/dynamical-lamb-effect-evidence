"""Open-system blue-sideband response and a bare-cavity parametric alternative.

All Hamiltonian and damping parameters are ordinary MHz (angular quantities / 2π).
The common 2π therefore cancels from stationary state and linear-response equations.
"""
import numpy as np


def lowering(size):
    return np.diag(np.sqrt(np.arange(1, size)), 1)


def commutator(matrix):
    identity = np.eye(len(matrix))
    return -1j * (np.kron(identity, matrix) - np.kron(matrix.T, identity))


def dissipator(jump):
    identity = np.eye(len(jump))
    rate = jump.conj().T @ jump
    return np.kron(jump.conj(), jump) - (np.kron(identity, rate) + np.kron(rate.T, identity))/2


class BlueResponse:
    """Exact Lindblad steady state and weak-probe susceptibility at a finite Fock cutoff."""
    def __init__(self, levels):
        # Qubit-first basis, column-vectorized density matrices.
        a = np.kron(np.eye(2), lowering(levels))
        sm = np.kron(lowering(2), np.eye(levels))
        n = a.T @ a
        e = sm.T @ sm
        pair = sm.T @ a.T
        identity = np.eye(len(a))
        self.measured_operators = [e, n]
        # Q = photon number - qubit excitation. The pump preserves Q;
        # the steady state has coherence order 0, the probe has order +1.
        charge = np.diag(n-e).round().astype(int)
        sectors = (charge[:,None] - charge[None,:]).ravel(order='F')
        self.zero, self.one = [np.flatnonzero(sectors==k) for k in (0,1)]
        pieces = [commutator(m) for m in (n, e, e@n, pair+pair.T)]
        pieces += [dissipator(j) for j in (a, sm, np.sqrt(2)*e)]
        self.zero_ops, self.one_ops = [np.stack([m[np.ix_(ix,ix)] for m in pieces])
                                       for ix in (self.zero,self.one)]
        self.source = commutator(a.T)[np.ix_(self.one,self.zero)]
        self.detect = a.T.ravel(order='F')[self.one]
        self.trace = identity.ravel(order='F')[self.zero]
        self.basis_size = len(a)
        self.probe_ref = 5347.0

    def matrices(self, x, f0, fg, pull, g, kappa, gamma, dephase):
        # f_e = f_g - pull, resonance defined by 2 f0 = f_q + f_e.
        coefficients = np.tile([fg-self.probe_ref, 0, -pull, g, kappa, gamma, dephase], (len(x),1))
        coefficients[:,1] = self.probe_ref-(fg-pull)-2*(x-f0)
        return tuple(np.einsum('xk,kij->xij',coefficients,ops) for ops in (self.zero_ops,self.one_ops))

    def stationary(self, zero_matrices):
        trace_system = zero_matrices.copy()
        trace_system[:,0,:] = self.trace
        rhs = np.zeros((len(trace_system),len(self.zero),1), complex)
        rhs[:,0,0] = 1
        return np.linalg.solve(trace_system, rhs)[...,0]

    def susceptibility(self, x, y, f0, fg, pull, g, kappa, gamma, dephase, direct=False):
        l0,l1 = self.matrices(x, f0,fg,pull,g,kappa,gamma,dephase)
        rho0 = self.stationary(l0)
        b = rho0 @ self.source.T
        omega = -1j * (y-self.probe_ref)
        if direct:
            ident = np.eye(len(self.one))
            systems = omega[None,:,None,None]*ident[None,None,:,:]-l1[:,None,:,:]
            rhs = np.broadcast_to(b[:,None,:,None],(*systems.shape[:2],len(self.one),1))
            return np.linalg.solve(systems,rhs)[...,0] @ self.detect
        w,v = np.linalg.eig(l1)
        residues = np.einsum('i,xij->xj',self.detect,v) * np.linalg.solve(v,b[...,None])[...,0]
        return (residues[:,None,:] / (omega[None,:,None]-w[:,None,:])).sum(axis=2)

    def observables(self, x, f0,fg,pull,g,kappa,gamma,dephase):
        l0,_ = self.matrices(x,f0,fg,pull,g,kappa,gamma,dephase)
        r0 = self.stationary(l0)
        return np.stack([np.real(r0 @ op.T.ravel(order='F')[self.zero]) for op in self.measured_operators], axis=-1)


def dce_response(x, y, center_at_ref, kappa, lam, xref=4790.0):
    """Exact linear response of one damped oscillator with H_pair/h = λ(a†²+a²)/2.

    Parameterize by its dressed resonance at xref, so a constant pump-induced shift
    does not provide spurious discrimination. The idler frequency is 2*x-y.
    """
    bare = xref + np.hypot(center_at_ref-xref, lam)
    signal = kappa/2 - 1j*(y[None,:]-bare)
    idler = kappa/2 - 1j*(y[None,:]+bare-2*x[:,None])
    return idler / (signal*idler-lam**2)


def dce_occupancy(delta2, kappa, lam):
    """Cold, isolated cavity, below threshold, detuning delta2 = 2*f_r - 2*f_flux."""
    return 2*lam**2/(kappa**2+delta2**2-4*lam**2)


def mixed_pair_element(detuning2, exchange, bare_blue, lam):
    """Floquet subspace |e,1>, |g,2> with its lower eigenvalue tuned to resonance."""
    hop = np.sqrt(2)*exchange
    energy, vectors = np.linalg.eigh([[hop**2/detuning2,hop],[hop,detuning2]])
    low = vectors[:,0]
    if low[0]<0:
        low = -low
    return low @ np.array([bare_blue,lam/np.sqrt(2)]), low


def exact_figure5(levels=5):
    """Independent excited-state endpoint with paper values, no Fig. 4 fit."""
    b = BlueResponse(levels)
    # At the blue resonance the choice of reference and small pull scarcely
    # affects the stationary populations; use f_g=f_e for the reported endpoint.
    return b.observables(np.array([0.]),0.,b.probe_ref,0.,.5,1.6,.0076,.003)[0]

class FiniteProbe:
    """Two-tone steady transmission at finite readout power in the double rotating frame.

    Eliminate trace and the probe-frequency independent coherence-order-zero block.
    The remaining inverse is a resolvent linear in probe frequency. One diagonalization
    per pump setting gives the transmission at all readout frequencies.
    """
    def __init__(self,levels):
        a=np.kron(np.eye(2),lowering(levels))
        sm=np.kron(lowering(2),np.eye(levels))
        n=a.T@a
        e=sm.T@sm
        q=n-e
        ap=sm.T@a.T
        matrices=[commutator(m) for m in (n,e,n@e,ap+ap.T,a+a.T)]
        matrices += [dissipator(j) for j in (a,sm,np.sqrt(2)*e)]
        tr=np.eye(len(a)).ravel(order='F')
        # Fix trace in row zero, whose derivative with respect to f_probe is zero.
        self.norm=np.zeros_like(matrices[0]); self.norm[0]=tr
        for m in matrices:
            m[0]=0
        dq=(np.diag(q)[:,None]-np.diag(q)[None,:]).round().ravel(order='F')
        self.z=np.flatnonzero(dq==0)
        self.r=np.flatnonzero(dq!=0)
        self.shift=1j*dq[self.r]
        self.source=np.zeros(len(tr)); self.source[0]=1
        self.trace_a=a.T.ravel(order='F')
        self.parts=np.stack(matrices)
        self.ref=5347.
        self.levels=levels

    def amplitude(self,x,y,f0,fg,pull,g,kappa,gamma,dephase,probe,g_slope=0,direct=False):
        coeff=np.tile([fg-self.ref,0.,-pull,g,probe,kappa,gamma,dephase],(len(x),1))
        coeff[:,1]=self.ref-(fg-pull)-2*(x-f0)
        coeff[:,3]=g*np.exp(g_slope*(x-f0)/5.)
        total=np.einsum('xk,kij->xij',coeff,self.parts)+self.norm
        z,r=self.z,self.r
        if direct:
            out=np.empty((len(x),len(y)),complex)
            for i,m in enumerate(total):
                mats=np.broadcast_to(m,(len(y),*m.shape)).copy()
                mats[:,r,r]+=(y-self.ref)[:,None]*self.shift
                rho=np.linalg.solve(mats,np.broadcast_to(self.source[None,:,None],(len(y),len(self.source),1)))[...,0]
                out[i]=rho@self.trace_a
            return out/probe
        zz=total[:,z[:,None],z]
        zr=total[:,z[:,None],r]
        rz=total[:,r[:,None],z]
        rr=total[:,r[:,None],r]
        rhs=np.concatenate([np.broadcast_to(self.source[z][None,:,None],(len(x),len(z),1)),zr],axis=2)
        elim=np.linalg.solve(zz,rhs)
        reduced=(rr-rz@elim[:,:,1:])/self.shift[None,:,None]
        rhs_r=-(rz@elim[:,:,:1])/self.shift[None,:,None]
        pole,vectors=np.linalg.eig(reduced)
        weights=np.linalg.solve(vectors,rhs_r)[...,0]
        residues=np.einsum('j,xjk->xk',self.trace_a[r],vectors)*weights
        return np.sum(residues[:,None,:]/((y-self.ref)[None,:,None]+pole[:,None,:]),axis=2)/probe
