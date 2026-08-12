#include "FlatFanNozzle/FlatFanNozzle.H"
#include "basicReactingMultiphaseCloud.H"
#include "reactingCloud.H" 
#include "reactingMultiphaseCloud.H"

namespace Foam
{
    makeInjectionModelType(FlatFanNozzle, basicReactingMultiphaseCloud);
}
