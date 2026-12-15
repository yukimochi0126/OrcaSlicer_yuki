#include "AntiSwaySupport.hpp"

#include "../BoundingBox.hpp"
#include "../ClipperUtils.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Flow.hpp"
#include "../Layer.hpp"
#include "../Model.hpp"
#include "../Print.hpp"
#include "../PrintConfig.hpp"
#include "../Surface.hpp"
#include "../TriangleSelector.hpp"
#include "../Fill/FillBase.hpp"

#include <boost/log/trivial.hpp>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>

namespace Slic3r {
namespace AntiSway {

namespace {

inline float S(double mm) { return float(scale_(mm)); }

inline Point to_point(const Vec2d &v) { return Point(coord_t(std::llround(v.x())), coord_t(std::llround(v.y()))); }

// A polyline parametrized by its arc length, in scaled coordinates. A closed path does not repeat its first point.
class ArcPath
{
public:
    ArcPath(const Points &pts, bool closed) : m_pts(pts), m_closed(closed)
    {
        m_cum.reserve(m_pts.size() + 1);
        m_cum.push_back(0.);
        const size_t num_segments = m_pts.size() < 2 ? 0 : (m_closed ? m_pts.size() : m_pts.size() - 1);
        for (size_t i = 0; i < num_segments; ++ i)
            m_cum.push_back(m_cum.back() + (m_pts[(i + 1) % m_pts.size()] - m_pts[i]).cast<double>().norm());
    }

    double length() const { return m_cum.back(); }

    Vec2d at(double s) const
    {
        const double len = this->length();
        if (m_pts.size() < 2 || len <= 0.)
            return m_pts.empty() ? Vec2d(Vec2d::Zero()) : Vec2d(m_pts.front().cast<double>());
        if (m_closed) {
            s = std::fmod(s, len);
            if (s < 0.)
                s += len;
        } else
            s = std::clamp(s, 0., len);
        size_t i = size_t(std::upper_bound(m_cum.begin(), m_cum.end(), s) - m_cum.begin());
        i = std::clamp<size_t>(i, 1, m_cum.size() - 1) - 1;
        const double seg = m_cum[i + 1] - m_cum[i];
        const double t   = seg > 0. ? (s - m_cum[i]) / seg : 0.;
        const Vec2d  a   = m_pts[i].cast<double>();
        const Vec2d  b   = m_pts[(i + 1) % m_pts.size()].cast<double>();
        return a + (b - a) * t;
    }

private:
    Points              m_pts;
    bool                m_closed;
    std::vector<double> m_cum;
};

// A rib: a buttress standing on the outline of the object, pointing away from it.
struct Rib
{
    Polygon   rect;   // footprint, long enough to be clipped by the band around the object
    Polylines lines;  // extrusion lines along the rib, before clipping
};

Rib make_rib(const Vec2d &origin, const Vec2d &dir, const Params &p, double reach_out)
{
    Rib r;
    const Vec2d  side(-dir.y(), dir.x());
    const int    num_lines = std::max(1, int(std::lround(p.rib_thickness / p.spacing)));
    const double half_w    = 0.5 * num_lines * p.spacing;
    // Reach slightly into the object, the part inside is clipped away later. Not further: a rib reaching through
    // a thin part would come out on its other side. A rib can't follow an object narrowing upwards anyway,
    // as it would hang over the object's top surface.
    const double reach_in  = std::max({ p.first_layer_gap, p.contact_gap, p.clearance }) + p.spacing;
    const Vec2d  a         = origin - dir * scale_(reach_in);
    const Vec2d  b         = origin + dir * scale_(reach_out);
    r.rect.points = { to_point(a - side * scale_(half_w)), to_point(b - side * scale_(half_w)),
                      to_point(b + side * scale_(half_w)), to_point(a + side * scale_(half_w)) };
    if (r.rect.is_clockwise())
        r.rect.reverse();
    for (int j = 0; j < num_lines; ++ j) {
        const double off = (j - 0.5 * (num_lines - 1)) * p.spacing;
        r.lines.emplace_back(to_point(a + side * scale_(off)), to_point(b + side * scale_(off)));
    }
    return r;
}

// Places `count` ribs evenly along a path running on the outline of `island`.
void place_ribs(const ArcPath &path, const ExPolygon &island, int count, const Params &p, double reach_out, std::vector<Rib> &ribs)
{
    const double len = path.length();
    if (count <= 0 || len < scale_(0.2))
        return;
    const double delta = std::min(scale_(1.), 0.25 * len);
    const double probe = scale_(0.3);
    for (int k = 0; k < count; ++ k) {
        const double s = (k + 0.5) * len / count;
        const Vec2d  o = path.at(s);
        Vec2d t = path.at(s + delta) - path.at(s - delta);
        if (t.squaredNorm() < 1.)
            continue;
        t.normalize();
        // Outward normal of a CCW contour. Verified against the island, as clipped paths may run either way.
        Vec2d nrm(t.y(), -t.x());
        const bool out_plus  = ! island.contains(to_point(o + nrm * probe));
        const bool out_minus = ! island.contains(to_point(o - nrm * probe));
        if (! out_plus && out_minus)
            nrm = -nrm;
        else if (! out_plus && ! out_minus)
            continue;
        ribs.emplace_back(make_rib(o, nrm, p, reach_out));
    }
}

// Ribs around an island: evenly along the whole outline, or only along the painted parts of it.
void ribs_for_island(const ExPolygon &island, const Polygons *painted_zone, const Params &p, double reach_out, std::vector<Rib> &ribs)
{
    if (island.contour.points.size() < 3 || island.area() < sqr(scale_(2. * p.spacing)))
        return;
    // Start at a well defined point, so that the ribs of a constant outline are placed the same way on every slicing.
    Points pts = island.contour.points;
    auto   it  = std::min_element(pts.begin(), pts.end(),
        [](const Point &a, const Point &b) { return a.y() < b.y() || (a.y() == b.y() && a.x() < b.x()); });
    std::rotate(pts.begin(), it, pts.end());
    if (painted_zone == nullptr) {
        ArcPath   path(pts, true);
        const int count = std::max(p.rib_min_count, int(std::lround(unscale<double>(path.length()) / p.rib_spacing)));
        place_ribs(path, island, count, p, reach_out, ribs);
    } else {
        Polyline contour(pts);
        contour.points.emplace_back(pts.front());
        for (const Polyline &portion : intersection_pl(Polylines{ contour }, *painted_zone)) {
            ArcPath   path(portion.points, false);
            const int count = std::max(1, int(std::lround(unscale<double>(path.length()) / p.rib_spacing)));
            place_ribs(path, island, count, p, reach_out, ribs);
        }
    }
}

} // namespace

std::vector<LayerOut> generate_layers(const std::vector<LayerIn> &layers, const Params &params, const std::function<void()> &throw_on_cancel)
{
    Params p = params;
    p.spacing           = std::max(p.spacing, 0.05);
    p.top_width         = std::max(p.top_width, p.spacing);
    p.base_width        = std::max(p.base_width, p.spacing);
    p.contact_interval  = std::max(1, p.contact_interval);
    p.top_gap_layers    = std::max(1, p.top_gap_layers);
    p.bottom_gap_layers = std::max(1, p.bottom_gap_layers);
    p.rib_spacing       = std::max(p.rib_spacing, 1.);
    p.rib_min_count     = std::max(1, p.rib_min_count);

    const size_t          num_layers = layers.size();
    std::vector<LayerOut> out(num_layers);
    if (num_layers == 0)
        return out;

    const double sp          = p.spacing;
    const bool   with_sleeve = p.style != Style::Ribs;
    const bool   with_ribs   = p.style != Style::Sleeve;

    auto is_contact = [&p](size_t i) { return i > 0 && (p.contact_interval == 1 || i % size_t(p.contact_interval) == 0); };
    // XY gap of the stabilizer body to the object.
    auto body_gap = [&p](size_t i) {
        return i == 0 ? p.first_layer_gap : (p.contact_interval == 1 ? p.contact_gap : std::max(p.clearance, p.contact_gap));
    };
    // XY gap of the line running next to the object. Smaller than the body gap on contact layers.
    auto line_gap = [&](size_t i) { return is_contact(i) ? p.contact_gap : body_gap(i); };

    const double max_gap   = std::max({ p.first_layer_gap, p.contact_gap, p.clearance });
    const double max_width = std::max(p.base_width, p.top_width);
    // Farthest a stabilizer may get from the object.
    const double reach     = max_width + max_gap + sp;

    // Painted placement: what is painted higher up has to be supported all the way down to the build plate,
    // thus accumulate the painted areas from the top down.
    double                z_top = layers.back().print_z;
    std::vector<Polygons> zone;
    if (p.painted_only) {
        zone.assign(num_layers, Polygons());
        Polygons acc;
        double   painted_top = -1.;
        for (size_t i = num_layers; i -- > 0;) {
            if (! layers[i].painted.empty()) {
                if (painted_top < 0.)
                    painted_top = layers[i].print_z;
                acc = acc.empty() ? union_(layers[i].painted) : union_(acc, layers[i].painted);
            }
            zone[i] = acc;
        }
        if (painted_top < 0.)
            // Nothing painted.
            return out;
        z_top = std::min(z_top, painted_top);
    } else if (p.max_z > 0.)
        z_top = std::min(z_top, p.max_z);

    // Width of the sleeve / length of the ribs: wide at the build plate, narrowing linearly to the top.
    const double z_bottom = layers.front().print_z;
    auto width_at = [&](double z) {
        const double t = z_top - z_bottom > EPSILON ? std::clamp((z - z_bottom) / (z_top - z_bottom), 0., 1.) : 1.;
        return p.base_width + (p.top_width - p.base_width) * t;
    };

    // The solid band next to the object consists of a whole number of lines following the outline of the object.
    const int dense_line_count   = std::max(1, int(std::lround(p.top_width / sp)));
    // Sleeves run the whole band around the object, ribs only get the contact line across their foot.
    const int outline_line_count = with_sleeve ? dense_line_count : 1;

    std::vector<Rib> ribs;
    Polygons         rib_rects;
    ExPolygons       prev_area;

    for (size_t i = 0; i < num_layers; ++ i) {
        if (throw_on_cancel)
            throw_on_cancel();
        const LayerIn &layer = layers[i];
        if (layer.print_z > z_top + EPSILON)
            break;
        if (layer.slices.empty()) {
            // Nothing to lean on: the stabilizer ends here.
            prev_area.clear();
            continue;
        }

        // Ribs stand on the islands of the first layer. Islands starting higher up only get ribs if the stabilizer
        // may stand on the object.
        if (with_ribs && (i == 0 || ! p.build_plate_only)) {
            const size_t old_size = ribs.size();
            Polygons     painted_zone;
            if (p.painted_only)
                painted_zone = offset(zone[i], S(1.));
            for (const ExPolygon &island : layer.slices)
                if (i == 0 || intersection_ex(island, layers[i - 1].slices).empty())
                    ribs_for_island(island, p.painted_only ? &painted_zone : nullptr, p, reach, ribs);
            if (ribs.size() > old_size) {
                for (size_t r = old_size; r < ribs.size(); ++ r)
                    rib_rects.emplace_back(ribs[r].rect);
                rib_rects = union_(rib_rects);
            }
        }

        const double   w     = width_at(layer.print_z);
        const double   gb    = body_gap(i);
        const double   gl    = line_gap(i);
        const Polygons model = to_polygons(layer.slices);
        const Polygons inner = offset(model, S(gb));

        // Candidate area of the stabilizer body.
        Polygons body;
        {
            Polygons band = diff(offset(model, S(gb + w)), inner);
            if (p.style == Style::Sleeve)
                body = std::move(band);
            else {
                body = intersection(band, rib_rects);
                if (p.style == Style::SleeveRibs)
                    // Thin sleeve of the solid band width, the ribs carry the wide foot.
                    body = union_(body, diff(offset(model, S(gb + dense_line_count * sp)), inner));
            }
        }
        // Keep the top Z distance below parts of the object overhanging the stabilizer.
        if (! body.empty()) {
            Polygons above;
            for (size_t j = i + 1; j < std::min(num_layers, i + 1 + size_t(p.top_gap_layers)); ++ j)
                polygons_append(above, offset(layers[j].slices, S(gb)));
            if (! above.empty())
                body = diff(body, above);
        }
        // Keep the bottom Z distance above the object: never lie on the top surface of the layers just below,
        // for example where the object narrows upwards faster than the XY gap per layer.
        Polygons below;
        for (size_t j = i > size_t(p.bottom_gap_layers) ? i - size_t(p.bottom_gap_layers) : 0; j < i; ++ j)
            polygons_append(below, to_polygons(layers[j].slices));
        if (! body.empty() && ! below.empty())
            body = diff(body, offset(below, S(gb)));
        if (p.painted_only && ! body.empty())
            body = intersection(body, zone[i]);
        // Stand on the stabilizer below (growing outwards up to max_growth_slope), on the build plate,
        // or on a top surface of the object below the bottom Z distance.
        if (i > 0 && ! body.empty()) {
            Polygons support_below = offset(prev_area, S(std::max(layer.height, 0.) * p.max_growth_slope));
            if (! p.build_plate_only && i >= size_t(p.bottom_gap_layers) + 1) {
                const size_t k    = i - 1 - size_t(p.bottom_gap_layers);
                Polygons     tops = to_polygons(layers[k].slices);
                for (size_t j = k + 1; j < i && ! tops.empty(); ++ j)
                    tops = diff(tops, layers[j].slices);
                polygons_append(support_below, std::move(tops));
            }
            body = support_below.empty() ? Polygons() : intersection(body, support_below);
        }
        // Contact layers: a lip reaching in from the body gap down to the contact gap.
        if (gl + EPSILON < gb && ! body.empty()) {
            Polygons lip = diff(offset(model, S(gb) + float(SCALED_EPSILON)), offset(model, S(gl)));
            lip  = intersection(lip, offset(body, S(gb - gl + 0.5 * sp)));
            if (! below.empty())
                lip = diff(lip, offset(below, S(gl)));
            body = union_(body, lip);
        }
        // Drop slivers too thin to be printed.
        ExPolygons area = body.empty() ? ExPolygons() : opening_ex(union_ex(body), S(0.25 * sp));
        prev_area = area;
        if (area.empty())
            continue;

        LayerOut &lo     = out[i];
        lo.area          = std::move(area);
        lo.contact_layer = is_contact(i);

        // Keep the lines inside the area: their centerlines at least ~half a spacing from its boundary.
        const Polygons clip = offset(lo.area, - S(0.4 * sp));
        if (clip.empty())
            continue;
        // Lines following the outline of the object, the first one at the contact gap.
        for (int k = 0; k < outline_line_count; ++ k) {
            Polylines loops = intersection_pl(to_polylines(offset(model, S(gl + (k + 0.5) * sp))), clip);
            append(k == 0 ? lo.contact_lines : lo.dense_lines, std::move(loops));
        }
        // Outer edge of the lines following the outline.
        const double outline_band = gl + outline_line_count * sp;
        if (with_ribs && ! ribs.empty()) {
            Polylines lines;
            for (const Rib &rib : ribs)
                append(lines, rib.lines);
            append(lo.dense_lines, diff_pl(intersection_pl(lines, clip), offset(model, S(outline_band - 0.1 * sp))));
        }
        if (p.style == Style::Sleeve) {
            // The widened foot beyond the solid band: an outline and a sparse pattern inside.
            ExPolygons foot = opening_ex(diff_ex(lo.area, offset(model, S(outline_band))), S(0.5 * sp));
            if (! foot.empty()) {
                lo.sparse_outline = to_polylines(offset(foot, - S(0.5 * sp)));
                lo.sparse_area    = offset_ex(foot, - S(sp));
            }
        }
    }
    return out;
}

} // namespace AntiSway

// Areas in front of the faces painted with the support enforcer, layer by layer, and the support enforcer volumes.
static void collect_painted_areas(PrintObject &object, const AntiSway::Params &p, std::vector<AntiSway::LayerIn> &in)
{
    const LayerPtrs    &layers = object.layers();
    std::vector<double> zs(layers.size());
    for (size_t i = 0; i < layers.size(); ++ i)
        zs[i] = layers[i]->slice_z;
    const double reach = std::max(p.base_width, p.top_width) + std::max({ p.first_layer_gap, p.contact_gap, p.clearance }) + 2. * p.spacing;
    auto to_scaled = [](const Vec2d &v) { return Point(coord_t(std::llround(scale_(v.x()))), coord_t(std::llround(scale_(v.y())))); };

    const Transform3d object_trafo = object.trafo_sliced();
    for (const ModelVolume *mv : object.model_object()->volumes) {
        if (! mv->is_model_part())
            continue;
        const indexed_triangle_set facets = mv->supported_facets.get_facets_strict(*mv, EnforcerBlockerType::ENFORCER);
        if (facets.indices.empty())
            continue;
        const Transform3d trafo    = object_trafo * mv->get_matrix();
        const bool        mirrored = trafo.matrix().block<3, 3>(0, 0).determinant() < 0.;
        std::vector<Vec3d> vertices(facets.vertices.size());
        for (size_t k = 0; k < vertices.size(); ++ k)
            vertices[k] = trafo * facets.vertices[k].cast<double>();
        for (const stl_triangle_vertex_indices &tri : facets.indices) {
            const Vec3d *v[3] = { &vertices[tri(0)], &vertices[tri(1)], &vertices[tri(2)] };
            Vec3d nrm = (*v[1] - *v[0]).cross(*v[2] - *v[0]);
            if (mirrored)
                nrm = -nrm;
            const double nlen = nrm.norm();
            Vec2d        n2(nrm.x(), nrm.y());
            // Faces close to horizontal belong to the normal support.
            if (nlen <= 0. || n2.norm() < 0.3 * nlen)
                continue;
            n2.normalize();
            const double zmin = std::min({ v[0]->z(), v[1]->z(), v[2]->z() });
            const double zmax = std::max({ v[0]->z(), v[1]->z(), v[2]->z() });
            for (auto it = std::lower_bound(zs.begin(), zs.end(), zmin); it != zs.end() && *it <= zmax; ++ it) {
                const double z   = *it;
                Vec2d        seg[2];
                int          cnt = 0;
                for (int e = 0; e < 3 && cnt < 2; ++ e) {
                    const Vec3d &a = *v[e];
                    const Vec3d &b = *v[(e + 1) % 3];
                    if ((a.z() <= z && b.z() > z) || (b.z() <= z && a.z() > z)) {
                        const double t = (z - a.z()) / (b.z() - a.z());
                        seg[cnt ++] = (a + (b - a) * t).head<2>();
                    }
                }
                if (cnt < 2)
                    continue;
                // The face sweeps the area in front of it.
                const Vec2d off = n2 * reach;
                Polygon quad;
                quad.points = { to_scaled(seg[0]), to_scaled(seg[1]), to_scaled(seg[1] + off), to_scaled(seg[0] + off) };
                if (std::abs(quad.area()) < sqr(scale_(0.01)))
                    continue;
                if (quad.is_clockwise())
                    quad.reverse();
                in[size_t(it - zs.begin())].painted.emplace_back(std::move(quad));
            }
        }
    }
    // Support enforcer volumes mark the stabilizer area as well.
    std::vector<Polygons> enforcers = object.slice_support_enforcers();
    for (size_t i = 0; i < enforcers.size() && i < in.size(); ++ i)
        polygons_append(in[i].painted, std::move(enforcers[i]));
    // Merge the areas of the neighbouring faces, close the slivers between them.
    tbb::parallel_for(tbb::blocked_range<size_t>(0, in.size()), [&in, &p](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i < range.end(); ++ i)
            if (! in[i].painted.empty())
                in[i].painted = offset(union_(in[i].painted), AntiSway::S(0.5 * p.spacing));
    });
}

void generate_anti_sway_support(PrintObject &object, const std::function<void()> &throw_on_cancel)
{
    const PrintObjectConfig &cfg    = object.config();
    LayerPtrs               &layers = object.layers();
    if (! cfg.anti_sway_support.value || layers.size() < 2)
        return;

    const auto t_start = std::chrono::steady_clock::now();

    AntiSway::Params p;
    switch (cfg.anti_sway_style.value) {
    case assRibs:       p.style = AntiSway::Style::Ribs;       break;
    case assSleeveRibs: p.style = AntiSway::Style::SleeveRibs; break;
    default:            p.style = AntiSway::Style::Sleeve;     break;
    }
    p.painted_only     = cfg.anti_sway_placement.value == aspPainted;
    p.contact_gap      = cfg.anti_sway_xy_gap.value;
    p.first_layer_gap  = cfg.anti_sway_first_layer_gap.value;
    p.contact_interval = cfg.anti_sway_contact_interval.value;
    p.clearance        = cfg.anti_sway_clearance.value;
    p.top_width        = cfg.anti_sway_top_width.value;
    p.base_width       = cfg.anti_sway_base_width.value;
    p.rib_thickness    = cfg.anti_sway_rib_thickness.value;
    p.rib_spacing      = cfg.anti_sway_rib_spacing.value;
    p.rib_min_count    = cfg.anti_sway_rib_min_count.value;
    p.build_plate_only = cfg.anti_sway_on_build_plate_only.value;

    if (! p.painted_only) {
        const double object_bottom = layers.front()->bottom_z();
        const double height        = cfg.anti_sway_height.get_abs_value(layers.back()->print_z - object_bottom);
        if (height <= EPSILON)
            return;
        p.max_z = object_bottom + height;
    }

    // Z distances, in object layers.
    const double layer_height = cfg.layer_height.value > EPSILON ? cfg.layer_height.value : layers.back()->height;
    p.top_gap_layers = std::max(1, int(std::ceil(cfg.support_top_z_distance.value / layer_height - EPSILON)));
    const double bottom_distance = cfg.support_bottom_z_distance.value > EPSILON ? cfg.support_bottom_z_distance.value : cfg.support_top_z_distance.value;
    p.bottom_gap_layers = std::max(1, int(std::ceil(bottom_distance / layer_height - EPSILON)));

    const Flow base_flow = support_material_flow(&object, float(layer_height));
    p.spacing = base_flow.spacing();

    std::vector<AntiSway::LayerIn> in(layers.size());
    for (size_t i = 0; i < layers.size(); ++ i) {
        in[i].print_z = layers[i]->print_z;
        in[i].height  = layers[i]->height;
        in[i].slices  = layers[i]->lslices;
    }
    if (p.painted_only)
        collect_painted_areas(object, p, in);

    std::vector<AntiSway::LayerOut> out = AntiSway::generate_layers(in, p, throw_on_cancel);
    in.clear();

    // Toolpaths. The stabilizer gives way to the normal support where both would overlap.
    const bool   contact_interface = cfg.anti_sway_contact_interface.value;
    const float  sparse_density    = float(std::clamp(p.spacing / std::max(cfg.anti_sway_infill_spacing.value, p.spacing), 0.05, 1.));
    BoundingBox  bbox              = object.bounding_box();
    bbox.offset(scale_(std::max(p.base_width, p.top_width) + 5.));

    struct Extruded {
        ExtrusionEntitiesPtr base;
        ExtrusionEntitiesPtr iface;   // "interface" is a macro on Windows
        ExPolygons           area;
    };
    std::vector<Extruded> extruded(layers.size());
    const SupportLayerPtrs &support_layers = object.support_layers();

    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(ipRectilinear));
        filler->set_bounding_box(bbox);
        for (size_t i = range.begin(); i < range.end(); ++ i) {
            AntiSway::LayerOut &lo = out[i];
            if (lo.empty())
                continue;
            if (throw_on_cancel)
                throw_on_cancel();
            const Layer &layer = *layers[i];
            const bool   first = i == 0;
            const Flow   flow  = first ? support_material_1st_layer_flow(&object, float(layer.height)) : support_material_flow(&object, float(layer.height));
            const Flow   iflow = first ? flow : support_material_interface_flow(&object, float(layer.height));

            // Normal support printed at the same height takes precedence.
            Polygons occupied;
            {
                auto it = std::lower_bound(support_layers.begin(), support_layers.end(), layer.bottom_z() + EPSILON,
                    [](const SupportLayer *sl, double z) { return sl->print_z < z; });
                for (; it != support_layers.end() && (*it)->print_z - (*it)->height < layer.print_z - EPSILON; ++ it) {
                    const SupportLayer &sl = **it;
                    polygons_append(occupied, to_polygons(sl.support_islands));
                    polygons_append(occupied, to_polygons(sl.base_areas));
                    polygons_append(occupied, sl.support_fills.polygons_covered_by_spacing());
                }
            }
            if (! occupied.empty()) {
                occupied = offset(union_(occupied), AntiSway::S(0.5 * p.spacing));
                lo.area           = diff_ex(lo.area, occupied);
                lo.contact_lines  = diff_pl(lo.contact_lines, occupied);
                lo.dense_lines    = diff_pl(lo.dense_lines, occupied);
                lo.sparse_outline = diff_pl(lo.sparse_outline, occupied);
                lo.sparse_area    = diff_ex(lo.sparse_area, occupied);
                if (lo.area.empty())
                    continue;
            }

            Extruded &ex = extruded[i];
            ex.area = std::move(lo.area);
            // Closed loops: stop a bit short of the start to avoid a blob at the seam.
            auto clip_loops = [](Polylines &polylines, double clip_length) {
                for (Polyline &pl : polylines)
                    if (pl.points.size() > 2 && pl.first_point() == pl.last_point())
                        pl.clip_end(clip_length);
            };
            clip_loops(lo.contact_lines, 0.15 * flow.scaled_spacing());
            clip_loops(lo.dense_lines, 0.15 * flow.scaled_spacing());
            clip_loops(lo.sparse_outline, 0.15 * flow.scaled_spacing());
            if (contact_interface && ! first)
                extrusion_entities_append_paths(ex.iface, std::move(lo.contact_lines), erSupportMaterialInterface, iflow.mm3_per_mm(), iflow.width(), iflow.height());
            else
                extrusion_entities_append_paths(ex.base, std::move(lo.contact_lines), erSupportMaterial, flow.mm3_per_mm(), flow.width(), flow.height());
            extrusion_entities_append_paths(ex.base, std::move(lo.dense_lines), erSupportMaterial, flow.mm3_per_mm(), flow.width(), flow.height());
            extrusion_entities_append_paths(ex.base, std::move(lo.sparse_outline), erSupportMaterial, flow.mm3_per_mm(), flow.width(), flow.height());
            if (! lo.sparse_area.empty()) {
                const float density     = first ? std::max(sparse_density, 0.5f) : sparse_density;
                filler->layer_id        = i;
                filler->z               = layer.print_z;
                filler->spacing         = flow.spacing();
                filler->angle           = float(M_PI / 4.);
                filler->overlap         = 0.;
                filler->link_max_length = coord_t(scale_(3. * flow.spacing() / density));
                FillParams fill_params;
                fill_params.density     = density;
                fill_params.dont_adjust = true;
                for (ExPolygon &expoly : lo.sparse_area) {
                    Surface   surface(stInternal, std::move(expoly));
                    Polylines polylines;
                    try {
                        polylines = filler->fill_surface(&surface, fill_params);
                    } catch (InfillFailedException &) {
                    }
                    extrusion_entities_append_paths(ex.base, std::move(polylines), erSupportMaterial, flow.mm3_per_mm(), flow.width(), flow.height());
                }
            }
        }
    });

    // Merge into the support layers, creating the missing ones at the object layer heights.
    SupportLayerPtrs &support_layers_mutable = object.support_layers();
    size_t            num_created = 0;
    size_t            num_layers_used = 0;
    for (size_t i = 0; i < layers.size(); ++ i) {
        Extruded &ex = extruded[i];
        if (ex.base.empty() && ex.iface.empty())
            continue;
        const Layer  &layer = *layers[i];
        SupportLayer *dst   = object.get_support_layer_at_printz(layer.print_z, EPSILON);
        if (dst == nullptr) {
            auto it = std::lower_bound(support_layers_mutable.begin(), support_layers_mutable.end(), layer.print_z,
                [](const SupportLayer *sl, double z) { return sl->print_z < z; });
            it  = object.insert_support_layer(it, 0, 0, layer.height, layer.print_z, layer.slice_z);
            dst = *it;
            ++ num_created;
        }
        // One collection per role: the G-code export picks the support extrusions by role.
        if (! ex.base.empty()) {
            auto *coll = new ExtrusionEntityCollection();
            coll->append(std::move(ex.base));
            dst->support_fills.entities.emplace_back(coll);
        }
        if (! ex.iface.empty()) {
            auto *coll = new ExtrusionEntityCollection();
            coll->append(std::move(ex.iface));
            dst->support_fills.entities.emplace_back(coll);
        }
        dst->support_islands = dst->support_islands.empty() ? std::move(ex.area) : union_ex(dst->support_islands, ex.area);
        ++ num_layers_used;
    }
    if (num_created > 0)
        for (size_t k = 0; k < support_layers_mutable.size(); ++ k)
            support_layers_mutable[k]->set_id(k);

    BOOST_LOG_TRIVIAL(info) << "Anti-sway support: " << num_layers_used << " layers, " << num_created << " support layers created, "
                            << std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() << " s";
}

} // namespace Slic3r
