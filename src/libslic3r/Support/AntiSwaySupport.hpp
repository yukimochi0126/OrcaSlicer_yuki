#ifndef slic3r_AntiSwaySupport_hpp_
#define slic3r_AntiSwaySupport_hpp_

// Anti-sway (lateral stabilizer) support.
//
// Normal support is only generated below overhangs. Tall and thin parts however fail because they sway, or get knocked
// over, when the nozzle drags them sideways. The stabilizer generated here stands next to the vertical walls of the
// object, separated from it by a very small XY gap (typically 0.05-0.1 mm), so that it holds the part in place while
// printing and can be peeled off afterwards. It widens toward the build plate for a stable foot.
//
// Shapes:   sleeve (surrounds the outline), ribs (a few buttresses), or a thin sleeve with ribs.
// Placement: around the whole object, or only in front of faces painted with the support enforcer
//            (and inside support enforcer volumes).
//
// The stabilizer is printed as support material, so the support filament / speed settings apply.

#include "../ExPolygon.hpp"
#include "../Polygon.hpp"
#include "../Polyline.hpp"

#include <functional>
#include <vector>

namespace Slic3r {

class PrintObject;

namespace AntiSway {

enum class Style { Sleeve, Ribs, SleeveRibs };

// All lengths in millimeters.
struct Params
{
    Style  style              = Style::Sleeve;
    // Only in front of painted faces / inside enforcer volumes (LayerIn::painted), otherwise around the whole object.
    bool   painted_only       = false;
    // XY gap to the object on contact layers.
    double contact_gap        = 0.08;
    // XY gap to the object on the first layer.
    double first_layer_gap    = 0.2;
    // Touch the object every N layers only. 1 = every layer.
    int    contact_interval   = 1;
    // XY gap to the object on the layers between contact layers (contact_interval > 1).
    double clearance          = 0.3;
    // Width of the sleeve / length of the ribs at the top and at the build plate. Linear in between.
    double top_width          = 1.2;
    double base_width         = 5.0;
    // print_z where the stabilizer ends (everywhere placement). <= 0: up to the top of the object.
    double max_z              = 0.;
    double rib_thickness      = 1.2;
    double rib_spacing        = 15.;
    int    rib_min_count      = 3;
    // Object layers kept free between the stabilizer and a part of the object overhanging it.
    int    top_gap_layers     = 1;
    // Object layers kept free between an object top surface and a stabilizer standing on it.
    int    bottom_gap_layers  = 1;
    // Only stabilizers standing on the build plate. Otherwise they may also stand on top surfaces of the object.
    bool   build_plate_only   = true;
    // Steepest outward growth of the stabilizer from one layer to the next, as dx/dz (1 = 45 degrees).
    double max_growth_slope   = 1.;
    // Extrusion spacing of the stabilizer lines.
    double spacing            = 0.42;
};

// One object layer as seen by the generator. Coordinates are scaled, in the frame of Layer::lslices.
struct LayerIn
{
    double     print_z  = 0.;
    double     height   = 0.;
    // Object islands (Layer::lslices).
    ExPolygons slices;
    // Painted placement only: area in front of the faces painted on this layer and the enforcer volumes on this layer.
    // Not accumulated over the layers above, the generator does that.
    Polygons   painted;
};

// Generated stabilizer of one layer.
struct LayerOut
{
    // The whole stabilizer area of this layer.
    ExPolygons area;
    // The line running next to the object at the contact gap.
    Polylines  contact_lines;
    // Other solid lines: the rest of the sleeve band, the ribs.
    Polylines  dense_lines;
    // Widened foot of the sleeve, to be filled with a sparse pattern, and its outline.
    ExPolygons sparse_area;
    Polylines  sparse_outline;
    // True if this layer touches the object at the contact gap.
    bool       contact_layer = false;

    bool empty() const { return area.empty(); }
};

// Pure geometry: computes the stabilizer of every object layer, bottom up.
std::vector<LayerOut> generate_layers(const std::vector<LayerIn> &layers, const Params &params,
                                      const std::function<void()> &throw_on_cancel = {});

} // namespace AntiSway

// Generates the anti-sway stabilizer of the object and merges it into the object's support layers, creating support
// layers at the object layer heights where needed. To be called at the end of the posSupportMaterial step, after the
// normal support was generated: the stabilizer gives way to the normal support where both would overlap.
void generate_anti_sway_support(PrintObject &object, const std::function<void()> &throw_on_cancel = {});

} // namespace Slic3r

#endif // slic3r_AntiSwaySupport_hpp_
