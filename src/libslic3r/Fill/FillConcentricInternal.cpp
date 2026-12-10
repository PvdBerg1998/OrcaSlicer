#include "../ClipperUtils.hpp"
#include "../ExPolygon.hpp"
#include "../Surface.hpp"
#include "../VariableWidth.hpp"
#include "Arachne/WallToolPaths.hpp"
#include "libslic3r/Fill/FillBase.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"

#include "FillConcentricInternal.hpp"
#include "FillConcentric.hpp"
#include <cassert>
#include <cstddef>
#include <algorithm>
#include <libslic3r/ShortestPath.hpp>
#include <vector>
#include <utility>
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r { class Surface; }

namespace Slic3r {

static void concentric_extrusions(const ExPolygons &areas, const FillParams &params, double nozzle, double spacing,
                                  coord_t loop_clipping, ExtrusionEntitiesPtr &out)
{
    ThickPolylines thick_polylines_out;

    for (const ExPolygon &expolygon : areas) {

        // no rotation is supported for this infill pattern
        Point   bbox_size = expolygon.contour.bounding_box().size();
        coord_t min_spacing = params.flow.scaled_spacing();

        coord_t                loops_count = std::max(bbox_size.x(), bbox_size.y()) / min_spacing + 1;
        Polygons               polygons = to_polygons(expolygon);

        Arachne::WallToolPathsParams input_params;
        input_params.min_bead_width = 0.85 * nozzle;
        input_params.min_feature_size = 0.25 * nozzle;
        input_params.wall_transition_length = 0.4;
        input_params.wall_transition_angle = 10;
        input_params.wall_transition_filter_deviation = 0.25 * nozzle;
        input_params.wall_distribution_count = 1;

        auto loops = circular_fill_loops(polygons, min_spacing, scaled<coord_t>(input_params.min_bead_width));
        if (loops.empty()) {
            Arachne::WallToolPaths wallToolPaths(polygons, min_spacing, min_spacing, loops_count, 0, params.layer_height, input_params);
            loops = wallToolPaths.getToolPaths();
        }
        std::vector<const Arachne::ExtrusionLine*> all_extrusions;
        for (Arachne::VariableWidthLines& loop : loops) {
            if (loop.empty())
                continue;
            for (const Arachne::ExtrusionLine& wall : loop)
                all_extrusions.emplace_back(&wall);
        }

        // Split paths using a nearest neighbor search.
        size_t firts_poly_idx = thick_polylines_out.size();
        Point  last_pos(0, 0);
        for (const Arachne::ExtrusionLine* extrusion : all_extrusions) {
            if (extrusion->empty())
                continue;

            ThickPolyline thick_polyline = Arachne::to_thick_polyline(*extrusion);
            if (extrusion->is_closed && thick_polyline.points.front() == thick_polyline.points.back() && thick_polyline.width.front() == thick_polyline.width.back()) {
                thick_polyline.points.pop_back();
                assert(thick_polyline.points.size() * 2 == thick_polyline.width.size());
                int nearest_idx = last_pos.nearest_point_index(thick_polyline.points);
                std::rotate(thick_polyline.points.begin(), thick_polyline.points.begin() + nearest_idx, thick_polyline.points.end());
                std::rotate(thick_polyline.width.begin(), thick_polyline.width.begin() + 2 * nearest_idx, thick_polyline.width.end());
                thick_polyline.points.emplace_back(thick_polyline.points.front());
            }
            thick_polylines_out.emplace_back(std::move(thick_polyline));
        }

        // clip the paths to prevent the extruder from getting exactly on the first point of the loop
        // Keep valid paths only.
        size_t j = firts_poly_idx;
        for (size_t i = firts_poly_idx; i < thick_polylines_out.size(); ++i) {
            clip_concentric_loop(thick_polylines_out[i], loop_clipping);
            if (thick_polylines_out[i].is_valid() && thick_polylines_out[i].length() >= 0.5 * scaled<double>(input_params.min_bead_width)) {
                if (j < i)
                    thick_polylines_out[j] = std::move(thick_polylines_out[i]);
                ++j;
            }
        }
        if (j < thick_polylines_out.size())
            thick_polylines_out.erase(thick_polylines_out.begin() + int(j), thick_polylines_out.end());

        reorder_by_shortest_traverse(thick_polylines_out);
    }

    ExtrusionEntityCollection *coll_nosort = new ExtrusionEntityCollection();
    coll_nosort->no_sort = true;

    if (!thick_polylines_out.empty()) {
        Flow new_flow = params.flow.with_spacing(float(spacing));
        ExtrusionEntityCollection gap_fill;
        variable_width(thick_polylines_out, params.extrusion_role, new_flow, gap_fill.entities);
        coll_nosort->append(std::move(gap_fill.entities));
    }

    if (!coll_nosort->entities.empty())
        out.push_back(coll_nosort);
    else
        delete coll_nosort;

}


void FillConcentricInternal::fill_surface_extrusion(const Surface*, const FillParams &params, ExtrusionEntitiesPtr &out)
{
    assert(print_config && print_object_config);
    concentric_extrusions(no_overlap_expolygons, params, params.flow.nozzle_diameter(), spacing, loop_clipping, out);
}

bool FillConcentricInternal::fill_uncovered(const ExPolygons &material, const ExPolygons &covered, const Flow &flow, ExtrusionEntitiesPtr &out)
{
    // Discard inter-bead cusps. Keep islands and holes in the original material mask.
    ExPolygons remaining = diff_ex(material, covered);
    const double spacing = flow.scaled_spacing();
    // Assess each contiguous omission independently. Ignore short bead-end pockets.
    const auto significant_gaps = [spacing](const ExPolygons &gaps) {
        ExPolygons opened = opening_ex(gaps, 0.5 * spacing);
        const double min_area = 8 * spacing * spacing;
        opened.erase(std::remove_if(opened.begin(), opened.end(), [min_area](const ExPolygon &gap) {
            return gap.area() < min_area;
        }), opened.end());
        return opened;
    };
    ExPolygons printable = significant_gaps(remaining);
    FillParams params;
    params.flow = flow;
    params.layer_height = flow.height();
    params.extrusion_role = erSolidInfill;
    for (int pass = 0; pass < 2 && !printable.empty(); ++pass) {
        const size_t start = out.size();
        concentric_extrusions(printable, params, flow.nozzle_diameter(), flow.spacing(), 0, out);
        if (out.size() == start)
            break;
        Polygons deposited;
        for (size_t i = start; i < out.size(); ++i)
            out[i]->polygons_covered_by_width(deposited, 0.f);
        remaining = diff_ex(remaining, union_ex(deposited));
        printable = significant_gaps(remaining);
    }
    return printable.empty();
}

} // namespace Slic3r
