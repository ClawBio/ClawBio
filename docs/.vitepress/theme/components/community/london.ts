// London close up, for the events held there (EventTrail.vue): the city as dots with the Thames left
// out, on the world map's grid (map.ts), 62 to a kilometre, and the places ClawBio has met at.
import { dotted } from './map.ts'
import type { City } from './map.ts'

const LAND = [
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+106',
  '0+66 76+30',
  '0+65 71+1 80+17 102+4',
  '0+64 66+11 84+12 98+3 103+3',
  '0+64 66+15 87+7 97+5 104+2',
  '0+64 65+19 90+1 96+6 105+1',
  '0+63 65+22 94+9 105+1',
  '0+63 65+25 91+12 105+1',
  '0+63 65+38 105+1',
  '0+63 65+38 105+1',
  '0+63 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+39 105+1',
  '0+62 64+40 105+1',
  '0+12 17+44 63+41 105+1',
  '0+11 18+43 63+41',
  '0+9 12+5 19+39 63+41',
  '0+9 11+6 19+28 60+45',
  '0+9 11+7 20+25 58+48',
  '2+7 11+7 20+22 47+59',
  '3+6 11+7 20+21 45+61',
  '0+1 3+6 11+7 20+20 43+63',
  '0+2 4+5 11+8 20+20 42+64',
  '0+3 5+3 10+9 20+19 41+65',
  '0+3 5+3 10+9 21+18 41+65',
  '0+4 6+1 9+10 21+18 41+65',
  '0+4 9+11 22+17 41+65',
  '0+5 6+14 23+15 40+66',
  '0+21 24+13 40+66',
  '0+22 25+11 39+67',
  '0+23 27+8 38+68',
]

export const londonPath = dotted(LAND)

export type SpotName = 'Imperial' | 'Westminster' | "King's" | 'UCL'

/** UCL stands half a kilometre too far east, so that the rex at Westminster does not cover it. */
export const SPOTS: Readonly<Record<SpotName, City>> = {
  Imperial: { x: 200, y: 121, dx: 0, dy: 36, anchor: 'middle' },
  Westminster: { x: 562, y: 92, dx: -14, dy: 14, anchor: 'end' },
  "King's": { x: 780, y: 437, dx: 14, dy: 12, anchor: 'start' },
  UCL: { x: 622, y: 60, dx: 14, dy: 14, anchor: 'start' },
}
