
#include "VBSWgamma/Wy2jEventClassifier.h"

#include <algorithm>
#include <iostream>

using namespace std;

Wy2jEventClassifier::Wy2jEventClassifier():
			m_maxNumOfPrts(15),
			m_doRedundantChecks(false),
			m_HSEventType(HSEventType::Unknown),
			m_HSEventFSPartN(HSEventFSPartN::Undefined),
			m_HSEventFSGluonN(0),
			m_HSEventQ(0.)
{
	;
}

Wy2jEventClassifier::~Wy2jEventClassifier(){
	;
}


void Wy2jEventClassifier::SetMaxNumOfParticels(size_t n)	{
	m_maxNumOfPrts=n;
}
void Wy2jEventClassifier::SetRedundantChecksFlag(bool flag){
	m_doRedundantChecks=flag;
}
size_t Wy2jEventClassifier::GetMaxNumOfParticles(){
	return m_maxNumOfPrts;
}
bool Wy2jEventClassifier::GetRedundantChecksFlag(){
	return m_doRedundantChecks;
}

void Wy2jEventClassifier::ResetContainers()	{
	m_HSEventType=HSEventType::Unknown;
	m_HSEventFSPartN=HSEventFSPartN::Undefined;
	m_HSEventFSGluonN=0;
	m_HSEventQ=0.;
	m_ISParticles.clear();
	m_FSParticles.clear();
}

int Wy2jEventClassifier::GetHSEventFSGluonN(){
	return m_HSEventFSGluonN;
}
int Wy2jEventClassifier::GetHSEventFSPartN(){
	return m_HSEventFSPartN;
}
int Wy2jEventClassifier::GetHSEventType(){
	return m_HSEventType;
}
float Wy2jEventClassifier::GetHSEventQ(){
	return m_HSEventQ;
}
std::vector<const xAOD::TruthParticle*> Wy2jEventClassifier::GetISParticles()	{
	return m_ISParticles;
}
std::vector<const xAOD::TruthParticle*> Wy2jEventClassifier::GetFSParticles()	{
	return m_FSParticles;
}


void Wy2jEventClassifier::Classify( const xAOD::TruthEventContainer* truthEvents, bool doClassification ){

	ResetContainers();

	if(!truthEvents) 		return;
	if(!truthEvents->at(0))	return;

	// N of particles
	size_t nPart = (size_t)truthEvents->at(0)->nTruthParticles();

	//get initial partons and Q from the PDF info record
	int id1 = 0; truthEvents->at(0)->pdfInfoParameter(id1,        xAOD::TruthEvent::PdfParam::PDGID1);
	int id2 = 0; truthEvents->at(0)->pdfInfoParameter(id2,        xAOD::TruthEvent::PdfParam::PDGID2);
	             truthEvents->at(0)->pdfInfoParameter(m_HSEventQ, xAOD::TruthEvent::PdfParam::Q);

	//to be retrieved from the LHE records
	int isPrtId1=0;
	int isPrtId2=0;
	std::vector<int> fsPrtIdVec;

	const xAOD::TruthParticle* initPrt1 = nullptr;
	const xAOD::TruthParticle* initPrt2 = nullptr;
	const xAOD::TruthVertex*   decayVtx1 = nullptr;
	const xAOD::TruthVertex*   decayVtx2 = nullptr;
	size_t nofoutprts = 0;
	size_t noffsgluons = 0;
	size_t noffsbquarks = 0;
	size_t noffstquarks = 0;
	size_t noffsleptons = 0;
	size_t noffsbosons = 0;
	size_t noffsgammas = 0;
	size_t noffsW = 0;
	size_t noffsZ = 0;
	size_t noffsH = 0;

	//Debug
	//	cout<<" ^^^^^^                                ^^^^^^^"<<endl;
	//	cout<<" ^^^^^^   Start Event Classification   ^^^^^^^"<<endl;
	for(size_t ip=0; ip<min(m_maxNumOfPrts, nPart); ip++)	{

		const xAOD::TruthParticle* particle = truthEvents->at(0)->truthParticle(ip);

		if(particle)	{

			//Debug
			//			if(isPrtId1==0 || isPrtId2==0)	{
			//				cout<<" pdg id = "<<particle->pdgId()<<" (bc: "<<particle->barcode()<<"   st: "<<particle->status()<<")"<<endl;
			//			}

			//step 1.
			//determine incoming partons, keep their pointers
			int barcode = particle->barcode();
			int status  = particle->status();

			//For Pythia LHE record only!
			if(barcode==3 && status==21)	{
				initPrt1 = particle;
				isPrtId1 = particle->pdgId();
				//Debug
				//				if(isPrtId1!=id1)	{
				//					cout<<"   !!! isPrtId1!=id1  ->  "<<isPrtId1<<" != "<<id1<<endl;
				//				}
			}

			//For Pythia LHE record only!
			if(barcode==4 && status==21)	{
				initPrt2 = particle;
				isPrtId2 = particle->pdgId();
				//Debug
				//				if(isPrtId2!=id2)	{
				//					cout<<"   !!! isPrtId2!=id2  ->  "<<isPrtId2<<" != "<<id2<<endl;
				//				}
			}

			if(isPrtId1==0 || isPrtId2==0)	continue;


			//step 2.
			//check that the incoming particles share the same decay vertex
			if(nofoutprts==0)	{

				decayVtx1 = initPrt1->decayVtx();
				decayVtx2 = initPrt2->decayVtx();

				if(decayVtx1 != decayVtx2)	{
					cout<<"   !!! The two initial partons don't share the same decay vertex  "<<endl;

					//set the corresponding branches of the output ttree to
					m_HSEventFSPartN = HSEventFSPartN::Undefined;
					m_HSEventType = HSEventType::Unknown;

					break; //leave the loop over truth particles
				}

				nofoutprts = decayVtx1->nOutgoingParticles();
				//				  cout<<" decayVtx: nofchildren = "<<nofoutprts<<endl;

				if(nofoutprts==0)	{
					cout<<"   !!! The two initial partons don't produce any outgoing particles  "<<endl;
					break;
				}

				m_ISParticles.push_back(initPrt1);
				m_ISParticles.push_back(initPrt2);

				continue;
			}


			//step 3.
			//determine all outgoing particles from the common decay vertex of the incoming partons
			const xAOD::TruthVertex* prodVtx = particle->prodVtx();

			if(prodVtx==decayVtx1)	{ //particle is one of the FS particles of the given hard scattering event

				m_FSParticles.push_back(particle);

				if(particle->pdgId()==21) {
					noffsgluons++;
					continue; //skip gluons
				}

				//Debug
				//				cout<<"  "<<fsPrtIdVec.size()<<":   pdgid  ="<<particle->pdgId()<<"   barcode="<<particle->barcode()<<"   status ="<<particle->status()<<endl;

				fsPrtIdVec.push_back(particle->pdgId());

				if(abs(particle->pdgId())==5)	{
					noffsbquarks++;
				}
				else if(abs(particle->pdgId())==6)	{
					noffstquarks++;
				}
				else if(particle->pdgId()==22)	{
					noffsbosons++;
					noffsgammas++;
				}
				else if(particle->pdgId()==23)	{
					noffsbosons++;
					noffsZ++;
				}
				else if(abs(particle->pdgId())==24)	{
					noffsbosons++;
					noffsW++;
				}
				else if(particle->pdgId()==25)	{
					noffsbosons++;
					noffsH++;
				}
				else if( abs(particle->pdgId())>10  &&  abs(particle->pdgId())<17 ) {
					noffsleptons++;
				}
				else {
				}

			}//
			else	{
				//Debug
				//				cout<<"     pdg id = "<<particle->pdgId()<<" (bc: "<<particle->barcode()<<"   st: "<<particle->status() <<")"<<endl;

				if(m_doRedundantChecks)	{
					//check if the particle is unexpectedly one of the initial ones
					const xAOD::TruthVertex* prtDecayVtx = particle->decayVtx();
					if(prtDecayVtx==decayVtx1)	{
						cout<<"        !!! Unexpected: the particle is one of the initial particles"
							<<"     pdg id = "<<particle->pdgId()<<" (bc: "<<particle->barcode()<<"   st: "<<particle->status() <<")"<<endl;
					}
				}
			}

			// more things, which need to be done with the IS/FS particles of the hard scattering vertex go here.
			//...
			//Otherwise, break the loop once all expected + one more unexpected outgoing particles of the hard scattering vertex are browsed
			if(m_FSParticles.size() > nofoutprts) break;

		}
		else	{
			//			  cout<<"WGamNtupleMaker::execute(): Can't access truth particle #"<<ip<<endl;
		}

	}//loop over truth particles


	//don't do the actual classification of hard-scattering events
	if(!doClassification) return;


	//step 4.
	//based on the counted number of different types of particles and the saved pdg id's
	//        of the incoming and outgoing particles, try to classify the hard process
	//...
	//	  cout<<" ********************************************************************************************* "<<endl;

	//MC truth record is ambiguous
	if(m_FSParticles.size() != nofoutprts)	{

		if(m_FSParticles.size() < nofoutprts)	{
			cout<<" !!!  Not all hard FS particles were found"<<endl;
		}
		else	{
			cout<<" !!! There are more hard FS particles found than the hard vertex knows"<<endl;
		}

		cout<<"     Dump pdg IDs:  ( ";
		for(auto iPrt : m_FSParticles)	{
			cout<<iPrt->pdgId()<<", ";
		}
		cout<<" )"<<endl;

		m_HSEventFSPartN = HSEventFSPartN::Undefined;
		m_HSEventType = HSEventType::Unknown;
	}

	//Unexpected multiplicity of either top-quarks, or EWK gauge bosons or b-quarks
	else if(noffstquarks>1 || noffsbosons>3 || noffsbquarks>2)	{

		cout<<" !!! Something not expected: noffstquarks>1 || noffsbosons>3 || noffsbquarks>2  -> "<<noffstquarks<<" "<<noffsbosons<<" "<<noffsbquarks<<endl;

		cout<<"     Dump pdg IDs:  ( ";
		for(auto i : fsPrtIdVec)	{
			cout<<i<<", ";
		}
		cout<<" )"<<endl;

		m_HSEventFSPartN = HSEventFSPartN::Undefined;
		m_HSEventType = HSEventType::Unknown;
	}

	//odd number of all kind of FS leptons (el,mu,tau and their neutrinos + anti-particles)
	else if(noffsleptons%2!=0)	{
		cout<<" !!! Impossible odd number of FS leptons =  "<<noffsleptons<<endl;

		cout<<"     Dump pdg IDs:  ( ";
		for(auto i : fsPrtIdVec)	{
			cout<<i<<", ";
		}
		cout<<" )"<<endl;

		m_HSEventFSPartN = HSEventFSPartN::Undefined;
		m_HSEventType = HSEventType::Unknown;
	}

	//Events, which can be classified
	else	{

		//Final State (FS) particles multiplicity. FS == outgoing from a hard scattering vertex.
		m_HSEventFSPartN = fsPrtIdVec.size();


		if( m_HSEventFSPartN == HSEventFSPartN::One )	{

			if(noffsW==1)	{
				m_HSEventType = HSEventType::W;
			}
			else if(noffsZ==1)	{
				m_HSEventType = HSEventType::Z;
			}
			else if(noffsH==1)	{
				m_HSEventType = HSEventType::H;
			}
			else	{
				cout<<" !!! Unexpected event of a single FS particle with pdgId[0]  = "<<fsPrtIdVec[1]<<endl;
				m_HSEventType = HSEventType::Unknown;
			}
		}



		else if( m_HSEventFSPartN == HSEventFSPartN::Two )	{
			//possible processes: single-top, di-bosons, others
			//impossible processes: b-quark(s) without t-quark

			//single-top
			if(noffstquarks==1)	{

				if(noffsbquarks>0)	{
					m_HSEventType = HSEventType::SchST;
				}
				else	{
					m_HSEventType = HSEventType::TchST;
				}

				//redundant checks   ----------------->
				if(m_doRedundantChecks)	{

					int initbpdgId  = abs(isPrtId1)==5 ? isPrtId1 : isPrtId2;
					int topindx     = abs(fsPrtIdVec[0])==6 ? 0 : 1;
					int partnerindx = topindx==0 ? 1 : 0;

					//sanity check
					if(abs(fsPrtIdVec[topindx])!=6) {
						cout<<" !!! INot expected that instead of t-quark there is particle with pdgId = "<<fsPrtIdVec[topindx]<<endl;
					}

					if(abs(isPrtId1)==5 && abs(isPrtId2)==5)	{
						cout<<" !!! Not expected that both initial partons are b-quarks "<<endl;
					}

					if(m_HSEventType == HSEventType::TchST)	{

						if(abs(fsPrtIdVec[partnerindx])>4)	{
							cout<<" !!! Not expected particle with pdgId = "<<fsPrtIdVec[partnerindx]<<endl;
						}

						if(abs(fsPrtIdVec[topindx] - initbpdgId) > 1)	{
							cout<<" !!! Not expected in t-channel b->t current "<<initbpdgId<<"->"<<fsPrtIdVec[topindx]<<endl;
						}
					}

					//s-channel
					else	{

						if(abs(fsPrtIdVec[partnerindx])!=5)	{
							cout<<" !!! Not expected particle with pdgId = "<<fsPrtIdVec[partnerindx]<<endl;
						}

						if( abs(fsPrtIdVec[topindx] - fsPrtIdVec[partnerindx]) == 1)	{
							cout<<" !!! Not expected in s-channel final state of (t,b) "<<fsPrtIdVec[topindx]<<","<<fsPrtIdVec[partnerindx]<<endl;
						}
					}
				}
				//<------------------------ redundant checks

			}//noffstquarks==1

			//di-bosons
			else if(noffsbosons==2)	{

				if(abs(fsPrtIdVec[0])==24)	{

					if(abs(fsPrtIdVec[1])==24)	{
						m_HSEventType = HSEventType::WW;
					}
					else if(fsPrtIdVec[1]==23)	{
						m_HSEventType = HSEventType::WZ;
					}
					else if(fsPrtIdVec[1]==22)	{
						m_HSEventType = HSEventType::WGamma;
					}
					else if(fsPrtIdVec[1]==25)	{
						m_HSEventType = HSEventType::WH;
					}
					else	{
						cout<<" !!! Unknown boson with pdgId[1] (|pdgId[0]|==24) = "<<fsPrtIdVec[1]<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(fsPrtIdVec[0]==22)	{

					if(abs(fsPrtIdVec[1])==24)	{
						m_HSEventType = HSEventType::WGamma;
					}
					else if(fsPrtIdVec[1]==23)	{
						m_HSEventType = HSEventType::ZGamma;
					}
					else if(fsPrtIdVec[1]==25)	{
						m_HSEventType = HSEventType::HGamma;
					}
					else if(fsPrtIdVec[1]==22)	{
						m_HSEventType = HSEventType::Others;
					}
					else	{
						cout<<" !!! Unknown boson with pdgId[1] (pdgId[0]==22) = "<<fsPrtIdVec[1]<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(fsPrtIdVec[0]==23)	{

					if(abs(fsPrtIdVec[1])==24)	{
						m_HSEventType = HSEventType::WZ;
					}
					else if(fsPrtIdVec[1]==22)	{
						m_HSEventType = HSEventType::ZGamma;
					}
					else if(fsPrtIdVec[1]==25)	{
						cout<<" !!! Impossible final state HZ --> tag as 'Unknown'"<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
					else if(fsPrtIdVec[1]==23)	{
						cout<<" !!! Impossible final state ZZ --> tag as 'Unknown'"<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
					else	{
						cout<<" !!! Unknown boson with pdgId[1] (pdgId[0]==23) = "<<fsPrtIdVec[1]<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(fsPrtIdVec[0]==25)	{

					if(abs(fsPrtIdVec[1])==24)	{
						m_HSEventType = HSEventType::WH;
					}
					else if(fsPrtIdVec[1]==22)	{
						m_HSEventType = HSEventType::HGamma;
					}
					else if(fsPrtIdVec[1]==23)	{
						cout<<" !!! Impossible final state HZ --> tag as 'Unknown'"<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
					else if(fsPrtIdVec[1]==25)	{
						cout<<" !!! Impossible final state HH --> tag as 'Unknown'"<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
					else	{
						cout<<" !!! Unknown boson with pdgId[1] (pdgId[0]==25) = "<<fsPrtIdVec[1]<<endl;
						m_HSEventType = HSEventType::Unknown;
					}
				}
				else	{

					cout<<" !!! Unknown boson with pdgId[0] = "<<fsPrtIdVec[0]<<endl;
					cout<<"     Dump pdg IDs:  ( ";
					for(auto i : fsPrtIdVec)	{
						cout<<i<<", ";
					}
					cout<<" )"<<endl;

					m_HSEventType = HSEventType::Unknown;
				}
			}//di-bosons

			//b-quark(s) without t-quark
			else if(noffsbquarks>0){

				cout<<" !!! There mustn't be any event with b-quark(s) without t-quark --> tag as 'Unknown' "<<endl;
				cout<<"     Dump pdg IDs:  ( ";
				for(auto i : fsPrtIdVec)	{
					cout<<i<<", ";
				}
				cout<<" )"<<endl;

				m_HSEventType = HSEventType::Unknown;
			}

			//on-shell light quark pairs (don't remember whether I have seen them though)
			else	{

				cout<<" !!! HSEventType::Others type event with 2 FS particles"<<endl;
				cout<<"     Dump pdg IDs:  ( ";
				for(auto i : fsPrtIdVec)	{
					cout<<i<<", ";
				}
				cout<<" )"<<endl;

				m_HSEventType = HSEventType::Others;
			}

		}//HSEventFSPartN::Two



		else if( m_HSEventFSPartN == HSEventFSPartN::Three )	{
			//possibilities: single top, three-bosons, boson and lepton-neutrino pair, boson and a quark pair (none, only one, or two b-quarks)

			//single-top
			if(noffstquarks==1)	{

				if(noffsbquarks==0)	{
					m_HSEventType = HSEventType::TchST;
				}
				else if(noffsbquarks==1)	{
					m_HSEventType = HSEventType::SchST;
				}
				else	{
					cout<<" !!! Unexpected number of FS b-quarks together with FS t-quark = "<<noffsbquarks<<endl;
					m_HSEventType = HSEventType::Unknown;
				}
			}

			else if(noffsbosons==3)	{

				m_HSEventType = HSEventType::ThreeBosons;
			}

			else if(noffsbosons==1)	{

				if(noffsW==1)	{

					if(noffsleptons==2)	{
						m_HSEventType = HSEventType::WLNu;
					}
					else if(noffsbquarks==0)	{
						m_HSEventType = HSEventType::WQQ;
					}
					else if(noffsbquarks==1) {
						m_HSEventType = HSEventType::WBQ;
					}

					else { //noffsbquarks==2
						m_HSEventType = HSEventType::WBB;
					}
				}
				else if(noffsZ==1)	{

					if(noffsleptons==2)	{
						m_HSEventType = HSEventType::ZLNu;
					}
					else	{

						cout<<" !!!  Unexpected event with one Z boson in the 3 FS particles category"<<endl;
						cout<<"     Dump pdg IDs:  ( ";
						for(auto i : fsPrtIdVec)	{
							cout<<i<<", ";
						}
						cout<<" )"<<endl;

						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(noffsH==1)	{

					if(noffsleptons==2)	{
						m_HSEventType = HSEventType::HLNu;
					}
					else	{

						cout<<" !!!  Unexpected event with one Higgs boson in the 3 FS particles category"<<endl;
						cout<<"     Dump pdg IDs:  ( ";
						for(auto i : fsPrtIdVec)	{
							cout<<i<<", ";
						}
						cout<<" )"<<endl;

						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(noffsgammas==1)	{

					cout<<" !!!  Unexpected event with one gamma boson in the 3 FS particles category"<<endl;
					cout<<"     Dump pdg IDs:  ( ";
					for(auto i : fsPrtIdVec)	{
						cout<<i<<", ";
					}
					cout<<" )"<<endl;

					m_HSEventType = HSEventType::Unknown;
				}

				else {

					cout<<" !!! Unexpected boson in the 3 FS particles category"<<endl;
					cout<<"     Dump pdg IDs:  ( ";
					for(auto i : fsPrtIdVec)	{
						cout<<i<<", ";
					}
					cout<<" )"<<endl;

					m_HSEventType = HSEventType::Unknown;
				}
			}
			else { // noffsbosons==0 || noffsbosons==2

				cout<<" !!! Unexpected event of the 3 FS particles category"<<endl;
				cout<<"     Dump pdg IDs:  ( ";
				for(auto i : fsPrtIdVec)	{
					cout<<i<<", ";
				}
				cout<<" )"<<endl;

				m_HSEventType = HSEventType::Unknown;
			}

		}//HSEventFSPartN::Three



		else if( m_HSEventFSPartN == HSEventFSPartN::Four )	{

			/////////////////////         VBS SIGNAL LIKE EVENTS       ///////////////////////////////
			//
			if(noffsW==1 && noffsgammas==1)	{//VBS signal signature

				if(noffsbquarks==0)	{

					if(noffsleptons==0)	{
						m_HSEventType = HSEventType::VBSLikeQQ;
					}
					else if(noffsleptons==2)	{
						m_HSEventType = HSEventType::ThreeBosonsLikeLNu;
					}
					else	{

						cout<<" !!! Unexpected WGamma event in the 4 FS particles category "<<endl;
						cout<<"     Dump pdg IDs:  ( ";
						for(auto i : fsPrtIdVec)	{
							cout<<i<<", ";
						}
						cout<<" )"<<endl;

						m_HSEventType = HSEventType::Unknown;
					}
				}
				else if(noffsbquarks==1)	{
					m_HSEventType = HSEventType::VBSLikeBQ;
				}
				else {//noffsbquarks==2
					m_HSEventType = HSEventType::WGammaBB;
				}
			}
			//
			/////////////////////         VBS SIGNAL LIKE EVENTS       ///////////////////////////////

			else if(noffsbosons==2)	{

				if(noffsleptons==2)	{
					m_HSEventType = HSEventType::ThreeBosonsLikeLNu;
				}
				else	{

					cout<<" !!! Unexpected two FS bosons in the 4 FS particles category "<<endl;
					cout<<"     Dump pdg IDs:  ( ";
					for(auto i : fsPrtIdVec)	{
						cout<<i<<", ";
					}
					cout<<" )"<<endl;

					m_HSEventType = HSEventType::Unknown;
				}
			}
			else	{
				cout<<" !!! HSEventType::Others type event with 4 FS particles, without 2 bosons"<<endl;
				cout<<"     Dump pdg IDs:  ( ";
				for(auto i : fsPrtIdVec)	{
					cout<<i<<", ";
				}
				cout<<" )"<<endl;

				m_HSEventType = HSEventType::Others;
			}

		}//HSEventFSPartN::Four



		else if( m_HSEventFSPartN == HSEventFSPartN::Five )	{
			//FS with light quarks only, one b-quark or a b-bbar pair

			//only light quarks in the final state
			if(noffsbquarks==0)	{
				m_HSEventType = HSEventType::QQFS;
			}
			//1 b-quark in the final state
			else if(noffsbquarks==1)	{
				m_HSEventType = HSEventType::BQFS;
			}
			//2 b-quarks in the final state
			else { //noffsbquarks==2
				m_HSEventType = HSEventType::BBFS;
			}

			//			  cout<<" !!! Five FS Particles in the event with type = "<<m_HSEventType<<endl;
			//			  cout<<"     Dump pdg IDs:  ( ";
			//			  for(auto i : fsPrtIdVec)	{
			//				  cout<<i<<", ";
			//			  }
			//			  cout<<" )"<<endl;

		}//HSEventFSPartN::Five



		//Unexpected multiplicity of hard scattering FS on-shell particles
		else	{

			cout<<" !!! Unexpected FS Particles Multiplicity = "<<m_HSEventFSPartN<<endl;
			cout<<"     Dump pdg IDs:  ( ";
			for(auto i : fsPrtIdVec)	{
				cout<<i<<", ";
			}
			cout<<" )"<<endl;

			m_HSEventFSPartN = HSEventFSPartN::Undefined;
			m_HSEventType = HSEventType::Unknown;
		}

		//		  cout<<" ********************************************************************************************* "<<endl;
		//		  cout<<"  This event with the final state on-shell particle multiplicity of "<<m_HSEventFSPartN<<endl;
		//		  cout<<"  is classified as type of '"<<m_HSEventType<<"'"<<endl;
		//		  cout<<" ********************************************************************************************* "<<endl;

	}

	//QCD NLO real emission gluons. Not relevant for LO samples.
	m_HSEventFSGluonN = noffsgluons;
}

