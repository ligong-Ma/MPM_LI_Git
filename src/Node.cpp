#include "Node.h"

#include "Config.h"

void Node::reset() const {

    for (int Bnum = 0; Bnum < Config::body_num; ++Bnum) {
        mass[Bnum] = 0;
        mv[Bnum][0] = mv[Bnum][1] = mv[Bnum][2] = 0;
        accel[Bnum][0] = accel[Bnum][1] = accel[Bnum][2] = 0;
        force[Bnum][0] = force[Bnum][1] = force[Bnum][2] = 0;

        Re[Bnum][0] = Re[Bnum][1] = Re[Bnum][2] = 0;
        capacity[Bnum]=0;

        if (!Config::contact_bool) continue;
        min_dis[Bnum] = 1e6;
        mass_grad[Bnum][0] = mass_grad[Bnum][1] = mass_grad[Bnum][2] = 0;
        relatedMps[Bnum].clear();
        list<int>().swap(relatedMps[Bnum]);
    }
}
