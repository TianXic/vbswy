#ifndef VBSWgamma_Wy2jEventTypeBase_H_
#define VBSWgamma_Wy2jEventTypeBase_H_

enum HSEventFSPartN : unsigned short {

			Undefined = 0,
			One = 1,
			Two = 2,
			Three = 3,
			Four = 4,
			Five = 5
};

enum HSEventType : unsigned short {

			Unknown = 0,
			//...
			VBSLikeQQ = 1,
			VBSLikeBQ = 2,
			//...
			//These three categories have contribution of diagrams with quartic couplings between four vector bosons
			ThreeBosons = 3,        //WWGamma, WZGamma, WHGamma(?)
			ThreeBosonsLikeLNu = 4, //W(lnu)WGamma, W(lnu)ZGamma, W(lnu)HGamma(?)
			WGammaBB = 5,           //b-pair from neutral boson decay or from off-shell s-channel single top production
			//...
			TchST = 6,
			SchST = 7,
			//...
			WQQ = 10,
			WBQ = 11,
			WBB = 12,
			WLNu = 13,
			ZLNu = 14,
			HLNu = 15, //(-)
			//...
			WGamma=22,
			WZ = 23,
			WW = 24,
			WH = 25, //(-)
			//...
			ZGamma=27,
			HGamma=28, //(-)
			//...
			W = 30,
			Z = 31,
			H = 32, //(-)
			//...
			QQFS = 35,
			BQFS = 36,
			BBFS = 37,
			//...
			Others = 39 //(-)
};


#include <TTreeReaderArray.h>

class Wy2jEventTypeBase	{
public :

	Wy2jEventTypeBase(){;}
	virtual ~Wy2jEventTypeBase(){;}

	bool isHSEventVBSLike(unsigned short);
	bool isHSEventVBSLikeBQ(unsigned short);
	bool isHSEventThreeBosons(unsigned short);
	bool isHSEventDiBosons(unsigned short);
	bool isHSEventTchST(unsigned short);
	bool isHSEventSchST(unsigned short);
	bool isHSEventVBFLike(unsigned short);
	bool isHSEventVBFLikeBQ(unsigned short);
	bool isHSEventVBplusLeptons(unsigned short);
	bool isHSEventVBplusLeptonsISR(unsigned short);

	bool isHSEventSensitiveToQuarticCouplings(unsigned short);

	bool isHSGammaISR(unsigned short, const TTreeReaderArray<int>&);
//	bool isHSGammaISR(unsigned short, const std::vector<int>&);
};


inline bool Wy2jEventTypeBase::isHSEventVBSLike(unsigned short type)	{
	if(type == HSEventType::VBSLikeQQ || type == HSEventType::VBSLikeBQ)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventVBSLikeBQ(unsigned short type)	{
	if(type == HSEventType::VBSLikeBQ)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventThreeBosons(unsigned short type)	{
	if(type == HSEventType::ThreeBosons)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventDiBosons(unsigned short type)	{
	if(HSEventType::WGamma <= type && type <= HSEventType::HGamma)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventTchST(unsigned short type)	{
	if(type == HSEventType::TchST)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventSchST(unsigned short type)	{
	if(type == HSEventType::SchST)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventVBFLike(unsigned short type)	{
	if(type == HSEventType::WQQ || type == HSEventType::WBQ)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventVBplusLeptons(unsigned short type)	{
	if(type == HSEventType::WLNu || type == HSEventType::ZLNu || type == HSEventType::ThreeBosonsLikeLNu)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventVBplusLeptonsISR(unsigned short type)	{
	if(type == HSEventType::ThreeBosonsLikeLNu)	return true;
	return false;
}

inline bool Wy2jEventTypeBase::isHSEventSensitiveToQuarticCouplings(unsigned short type)	{
	if(	  type == HSEventType::VBSLikeQQ   || type == HSEventType::VBSLikeBQ)	{
		return true;
	}
	else if( type == HSEventType::ThreeBosons || type == HSEventType::ThreeBosonsLikeLNu)	{
		return true;
	}
	else if(type == HSEventType::QQFS || type == HSEventType::BQFS || type == HSEventType::BBFS)	{
		return true;
	}
	else	{
		return false;
	}
}

inline bool Wy2jEventTypeBase::isHSGammaISR(unsigned short type, const TTreeReaderArray<int>& FSParticlePdgIDs)	{
	if(	  type <= HSEventType::WGammaBB   && type != HSEventType::Unknown)	{
		return true;
	}
	else if(type == HSEventType::WGamma || type == HSEventType::ZGamma || type == HSEventType::HGamma) {
		return true;
	}
	else if(type >= HSEventType::QQFS && type != HSEventType::Others )	{
		return true;
	}
	else if(type == HSEventType::TchST || type == HSEventType::SchST)	{
		for(auto fsprt_pdgid : FSParticlePdgIDs)	{
			if(fsprt_pdgid == 22)	return true;
		}
		return false;
	}
	else	{
		return false;
	}
}

#endif /* VBSWgamma_Wy2jEventtTypeBase_H_ */
