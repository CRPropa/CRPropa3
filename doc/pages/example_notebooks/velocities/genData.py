import multiprocessing as mp
import numpy as np
import crpropa as cp

Masses = np.linspace(cp.mass_electron, cp.nuclearMass(132, 82), 1000)
Energies = np.logspace(np.log10(1.e-10*cp.eV), np.log10(1*cp.PeV), 1000000)
gamma = lambda e: cp.Candidate(cp.nucleusId(1,1), e).current.getLorentzFactor()

def getMassDependentLorentzFactorLimit(mass):
	LorentzFactors = []
	SpeedsRel = []
	SpeedsNonRel = []
	for energy in Energies:
		cp.setRelativisticLimit(1)
		Proton = cp.Candidate(
			cp.nucleusId(1, 1),
			energy
		)
		Proton.current.setMass(mass)
		Proton.current.setEnergy(energy)

		SpeedsRel.append(Proton.current.getSpeed())

		cp.setRelativisticLimit(np.inf)
		Proton = cp.Candidate(
			cp.nucleusId(1, 1),
			energy
		)
		Proton.current.setMass(mass)
		Proton.current.setEnergy(energy)
		SpeedsNonRel.append(Proton.current.getSpeed())

		LorentzFactors.append(Proton.current.getLorentzFactor())
	SpeedsRel = np.array(SpeedsRel)
	SpeedsNonRel = np.array(SpeedsNonRel)
	LorentzFactors = np.array(LorentzFactors)

	relVels = SpeedsRel/SpeedsNonRel
	closeValues1 = Energies[np.isclose(relVels, np.ones(relVels.shape))]/cp.eV
	closeValues2 = Energies[np.isclose(relVels, np.ones(relVels.shape), 0.001)]/cp.eV
	return [
		closeValues1[125],
		closeValues2[-1],
		gamma(closeValues1[125]*cp.eV),
		gamma(closeValues2[-1]*cp.eV)
	]


if __name__=="__main__":
	# calculate plot data for "Lorentz Factor Limits for Increasing Particle Mass" plot
	with mp.Pool(mp.cpu_count()) as p:
		limitResults = np.array(p.map(getMassDependentLorentzFactorLimit, Masses))

	np.savetxt("testVal.txt", limitResults, header="lowerE upperE lowerG upperG", fmt="%.32e")