const list = document.querySelector('main');
const controls = document.querySelector('nav');
const papers = Array.from(list.children);
const order = document.querySelector('select');
let selected = 'all';
function display() {
  const items = order.value === 'asc' ? papers.slice().reverse() : papers;
  for (const item of items) {
    item.hidden = selected !== 'all' && item.dataset.topic !== selected;
    list.append(item);
  }
}
for (const button of controls.querySelectorAll('button')) {
  button.addEventListener('click', () => {
    selected = button.value;
    controls.querySelector('[aria-pressed="true"]').setAttribute('aria-pressed','false');
    button.setAttribute('aria-pressed','true');
    display();
  });
}
order.addEventListener('change',display);
controls.hidden = false;
display();
