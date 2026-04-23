#ifndef VBSWgamma_Wy2jEventClassifier_H_
#define VBSWgamma_Wy2jEventClassifier_H_

#include <VBSWgamma/Wy2jEventTypeBase.h>

#include "xAODTruth/TruthParticle.h"
#include "xAODTruth/TruthEventContainer.h"

#include <vector>
#include <map>

//Tool for a classification of MC events in the EWK Wgamma2j samples
//based on the in- and out-going on-shell particles of a hard scattering vertex
class Wy2jEventClassifier : public Wy2jEventTypeBase {

public:

	Wy2jEventClassifier();
	virtual ~Wy2jEventClassifier();

	virtual void  Classify( const xAOD::TruthEventContainer*, bool doClassification=false );

	int   GetHSEventType();
	int   GetHSEventFSPartN();
	int   GetHSEventFSGluonN();
	float GetHSEventQ();

	std::vector<const xAOD::TruthParticle*>       GetISParticles();
	std::vector<const xAOD::TruthParticle*>       GetFSParticles();

	void   SetMaxNumOfParticels(size_t);
	size_t GetMaxNumOfParticles();

	void  SetRedundantChecksFlag(bool);
	bool  GetRedundantChecksFlag();

	void  ResetContainers();

private:

	//setting variables
	size_t m_maxNumOfPrts;

	bool  m_doRedundantChecks;

	//output variables
	int   m_HSEventType;
	int   m_HSEventFSPartN;
	int   m_HSEventFSGluonN;
	float m_HSEventQ;

	std::vector<const xAOD::TruthParticle*> m_ISParticles;
	std::vector<const xAOD::TruthParticle*> m_FSParticles;

};

#endif /* VBSWgamma_Wy2jEventClassifier_H_ */
