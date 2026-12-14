#ifndef slic3r_FillConcentric_hpp_
#define slic3r_FillConcentric_hpp_

#include "libslic3r/ExPolygon.hpp"
#include "FillBase.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include <utility>
#include "libslic3r/Polyline.hpp"

namespace Slic3r { class Point; }

namespace Slic3r {

std::vector<Arachne::VariableWidthLines> circular_fill_loops(const Polygons &outline, coord_t spacing, coord_t min_width);
void concentric_fill_paths(const Polygons &outline, const FillParams &params, coord_t spacing, coord_t seam_gap, ThickPolylines &paths);
void clip_concentric_loop(ThickPolyline &line, coord_t seam_gap);

class FillConcentric : public Fill
{
public:
    ~FillConcentric() override = default;
    ThickPolylines fill_surface_arachne(const Surface *surface, const FillParams &params) override;
    bool is_self_crossing() override { return false; }

protected:
    Fill* clone() const override { return new FillConcentric(*this); };
	void _fill_surface_single(
	    const FillParams                &params, 
	    unsigned int                     thickness_layers,
	    const std::pair<float, Point>   &direction, 
	    ExPolygon     		             expolygon,
	    Polylines                       &polylines_out) override;

	void _fill_surface_single(const FillParams& params,
		unsigned int                   thickness_layers,
		const std::pair<float, Point>& direction,
		ExPolygon                      expolygon,
		ThickPolylines& thick_polylines_out) override;

    bool no_sort() const override { return true; }
};

} // namespace Slic3r

#endif // slic3r_FillConcentric_hpp_
