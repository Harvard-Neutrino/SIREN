#ifndef SIREN_serializable_H
#define SIREN_serializable_H

#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/DarkNewsCrossSection.h"
#include "SIREN/interactions/DarkNewsDecay.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/IsotropicTwoBodyDecay.h"
#include "SIREN/interactions/DISFromSpline.h"
#include "SIREN/interactions/ElasticScattering.h"
#include "SIREN/interactions/HNLDipoleFromTable.h"
#include "SIREN/interactions/HNLDipoleDISFromSpline.h"
#include "SIREN/interactions/HNLDISFromSpline.h"
#include "SIREN/interactions/ElectroweakDecay.h"
#include "SIREN/interactions/HNLDecay.h"
#include "SIREN/interactions/HNLDipoleDecay.h"
#include "SIREN/interactions/TrivialCrossSection.h"
#include "SIREN/interactions/QuarkDISFromSpline.h"
#include "SIREN/interactions/DMesonELoss.h"
#include "SIREN/interactions/CharmMesonDecay.h"
#include "SIREN/interactions/CharmMesonDecay3Body.h"
#ifdef SIREN_HAS_PYTHIA8
#include "SIREN/interactions/PythiaDISCrossSection.h"
#endif
#ifdef SIREN_HAS_MARLEY
#include "SIREN/interactions/MarleyCrossSection.h"
#endif

#endif // SIREN_serializable_H
